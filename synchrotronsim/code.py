# -*- coding: utf-8 -*-
"""Логика контуров как документ хранилища: ИСХОДНЫЙ ТЕКСТ модулей + хэш (docs/LIBRARY_ARCHITECTURE.md §8.25).

Контур управления — класс-наследник `control.Controller`, обычно в своём .py-файле. Чтобы опыт был воспроизводим
и переносим (другой компьютер, Colab, через год), в хранилище кладётся не «копия класса» (pickle класса хранит
лишь ссылку «модуль.имя» — код не сохраняется), а ИСХОДНЫЙ ТЕКСТ модуля и его вспомогательных модулей:

    from synchrotronsim import code
    ref = code.put("my_loops/smart_fofb.py", name="FOFB с упреждением")   # → Ref code:<sha256>
    cls = code.load(ref)                                                   # класс контура (из исходника)
    LoopSpec("fofb_x", kind="code", code=str(ref), params={"gain": 0.3})   # контур опыта по ссылке

СВЯЗКА (bundle) — канонический JSON: формат, точка входа «модуль:Класс», пакет точки входа (для относительных
импортов платформы), версия API контура (`control.controller.API_VERSION`) и {модуль: исходник}. Отпечаток —
sha256 этих байт: один и тот же текст = одна ревизия на любой машине (переводы строк приводятся к \\n), блоб в
хранилище не дублируется. Подпись (name, note) в отпечаток не входит — она в указателе `<store>/code/index.jsonl`.

ЗАМЫКАНИЕ ЗАВИСИМОСТЕЙ — вспомогательные модули из ПАПКИ контура (импортируемые абсолютно: `import helpers`,
`from helpers import f`), рекурсивно; дополнительные — `include=[пути]`. Платформа (control, synchrotronsim, модули
корня проекта) и сторонние пакеты (numpy, scipy…) не копируются — они часть среды; совместимость с платформой
задаёт версия API: другая старшая цифра — отказ, младшая — предупреждение. Если папка контура — внутри платформы
(control/controllers), соседние модули — платформа, в связку идёт только сам файл.

ЗАГРУЗКА — модули пишутся файлами в кэш `<store>/code/modules/<sha>/` (трассировки ошибок показывают настоящие
строки кода) и импортируются под уникальными именами; вспомогательные модули связки видны коду связки по своим
именам на время загрузки (импорт вспомогательных — на верхнем уровне модуля, как обычно). Класс кэшируется по
отпечатку.

ДОВЕРИЕ — загрузить связку = выполнить чужой код. Положенное в своё хранилище (`put`) доверено сразу; полученное
извне (пакет опыта, файл, другая площадка) — только после `trust(ref)` или `load(..., trust=True)` (список доверенных —
`<store>/code/trusted.json`). До этого `load` отказывает с перечнем модулей и размеров — смотрите код через `get`.
"""
from __future__ import annotations

import ast
import hashlib
import importlib.machinery
import importlib.util
import inspect
import io
import json
import os
import sys
import warnings
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Tuple

FORMAT = "synchrotronsim.code/1"
_LOADED: Dict[str, type] = {}                     # отпечаток → класс (на процесс)
_REGISTERED: Dict[str, "CodeBundle"] = {}         # связки из пакетов опытов (без хранилища)
_TRUSTED_SESSION: set = set()                     # доверенные в этом процессе (пакеты, trust=True)
PLATFORM_TOP = ("control", "synchrotronsim", "client", "gui", "undulators")


class CodeError(RuntimeError):
    """Связка не читается/не загружается: формат, версия API, нет блоба, нет класса."""


class UntrustedCodeError(CodeError):
    """Связка не доверена: её код не выполняется без trust(ref) или load(..., trust=True)."""


def api_version() -> str:
    from control.controller import API_VERSION
    return API_VERSION


def _norm(src: str) -> str:
    return src.replace("\r\n", "\n").replace("\r", "\n")


@dataclass(frozen=True)
class CodeBundle:
    """Связка исходников (см. шапку). modules — {имя модуля: текст}; entry — «модуль:Класс»."""
    entry: str
    modules: Dict[str, str]
    package: str = ""
    api: str = ""
    name: str = ""
    note: str = ""

    def content(self) -> dict:
        return {"format": FORMAT, "entry": self.entry, "package": self.package, "api": self.api,
                "modules": {k: _norm(v) for k, v in sorted(self.modules.items())}}

    def to_bytes(self) -> bytes:
        return json.dumps(self.content(), ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode("utf-8")

    @property
    def sha(self) -> str:
        return hashlib.sha256(self.to_bytes()).hexdigest()

    @property
    def ref(self):
        from .store import Ref
        return Ref("code", self.sha)

    @classmethod
    def from_bytes(cls, data: bytes, name: str = "", note: str = "") -> "CodeBundle":
        try:
            d = json.loads(data.decode("utf-8"))
        except (UnicodeDecodeError, ValueError) as e:
            raise CodeError(f"связка кода не читается: {e}") from e
        if d.get("format") != FORMAT:
            raise CodeError(f"формат связки {d.get('format')!r}, ожидался {FORMAT}")
        b = cls(entry=d["entry"], modules=dict(d["modules"]), package=d.get("package", ""), api=d.get("api", ""),
                name=name, note=note)
        if b.to_bytes() != data:
            raise CodeError("связка кода не в канонической форме — повреждена или собрана не этой библиотекой")
        return b

    def summary(self) -> str:
        mods = ", ".join(f"{k} ({len(v.splitlines())} строк)" for k, v in sorted(self.modules.items()))
        return f"code:{self.sha[:12]} «{self.name or self.entry}» вход {self.entry}, API {self.api}; модули: {mods}"


# ---------------------------------------------------------------------------------------------- упаковка
def _project_root() -> str:
    from .db import PROJECT_ROOT
    return os.path.abspath(PROJECT_ROOT)


def _inside(path: str, folder: str) -> bool:
    path, folder = os.path.normcase(os.path.abspath(path)), os.path.normcase(os.path.abspath(folder))
    return path == folder or path.startswith(folder + os.sep)


def _in_platform(folder: str) -> bool:
    """Папка — корень проекта или внутри пакета платформы ⇒ соседние модули — платформа, не связка."""
    pr = _project_root()
    if os.path.normcase(os.path.abspath(folder)) == os.path.normcase(pr):
        return True
    return any(_inside(folder, os.path.join(pr, p)) for p in PLATFORM_TOP)


def _imports(src: str) -> List[str]:
    """Абсолютные импорты модуля (имена «a.b»); относительные — не связка (платформа или ошибка)."""
    out = []
    for node in ast.walk(ast.parse(src)):
        if isinstance(node, ast.Import):
            out += [a.name for a in node.names]
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            out.append(node.module)
            out += [f"{node.module}.{a.name}" for a in node.names]
    return out


def _local_file(name: str, root: str) -> Optional[str]:
    if name.split(".")[0] in PLATFORM_TOP:
        return None
    base = os.path.join(root, *name.split("."))
    for p in (base + ".py", os.path.join(base, "__init__.py")):
        if os.path.isfile(p):
            return p
    return None


def _classes(src: str) -> List[str]:
    return [n.name for n in ast.parse(src).body if isinstance(n, ast.ClassDef)]


def pack(target, entry: Optional[str] = None, include: Iterable[str] = (), name: str = "",
         note: str = "") -> CodeBundle:
    """Связка из класса контура или пути к .py. entry — имя класса (у файла с одним классом можно не задавать);
    include — дополнительные файлы-модули (имя модуля = имя файла)."""
    package = ""
    if inspect.isclass(target):
        path = inspect.getsourcefile(target)
        if not path:
            raise CodeError(f"у {target!r} нет исходного файла (класс из консоли/exec не упаковать — сохраните в .py)")
        entry = entry or target.__name__
        mod = target.__module__
        if "." in mod and not mod.startswith("_plugin_"):
            package = mod.rpartition(".")[0]
    else:
        path = str(target)
        if not os.path.isfile(path):
            raise CodeError(f"нет файла {path}")
    path = os.path.abspath(path)
    with io.open(path, encoding="utf-8") as f:
        src = f.read()
    stem = os.path.splitext(os.path.basename(path))[0]
    cls_names = _classes(src)
    if entry is None:
        if len(cls_names) != 1:
            raise CodeError(f"{path}: классов {cls_names} — укажите entry=<имя класса>")
        entry = cls_names[0]
    if entry not in cls_names:
        raise CodeError(f"{path}: класса {entry} нет на верхнем уровне модуля (есть {cls_names})")
    if not package:
        pr = _project_root()
        rel = os.path.relpath(path, pr)
        parts = rel.replace("\\", "/").split("/")
        if parts[0] in PLATFORM_TOP and len(parts) > 1:          # файл внутри пакета платформы — его пакет
            package = ".".join(parts[:-1])
    modules = {stem: src}
    root = os.path.dirname(path)
    if not _in_platform(root):                                # замыкание по папке контура
        todo = [stem]
        while todo:
            m = todo.pop()
            for imp in _imports(modules[m]):
                parts = imp.split(".")
                for k in range(1, len(parts) + 1):               # «a.b» — и сам модуль, и пакет-родитель «a»
                    mn = ".".join(parts[:k])                     # не «name»: это аргумент pack (имя связки)
                    if mn in modules:
                        continue
                    p = _local_file(mn, root)
                    if p is not None:
                        with io.open(p, encoding="utf-8") as f:
                            modules[mn] = f.read()
                        todo.append(mn)
    for p in include:
        with io.open(p, encoding="utf-8") as f:
            modules[os.path.splitext(os.path.basename(p))[0]] = f.read()
    return CodeBundle(entry=f"{stem}:{entry}", modules=modules, package=package, api=api_version(),
                      name=name or entry, note=note)


# ---------------------------------------------------------------------------------------------- хранилище
def _store(store=None):
    if store is None:
        from .store import open_store
        store = open_store()
    return store


def _code_dir(store=None) -> str:
    # своё хранилище — его папка; сетевое (RemoteStore) — локальная папка клиента: указатель, доверие и кэш модулей —
    # решение и забота этого компьютера, связки же ходят блобами сервера
    d = (getattr(store, "dir", None) or getattr(store, "state_dir", None)) if store is not None else None
    if not d:
        d = os.environ.get("SS_CODE_DIR") or os.path.join(_project_root(), "workspace", "store")
    return os.path.join(d, "code")


def _sha_of(ref) -> str:
    s = str(ref)
    if s.startswith("code:"):
        s = s[5:]
    return s.partition("@")[0].strip()


def _index(store) -> List[dict]:
    p = os.path.join(_code_dir(store), "index.jsonl")
    if not os.path.exists(p):
        return []
    with io.open(p, encoding="utf-8") as f:
        return [json.loads(l) for l in f if l.strip()]


def _trusted_path(store) -> str:
    return os.path.join(_code_dir(store), "trusted.json")


def _trusted(store) -> set:
    p = _trusted_path(store)
    if not os.path.exists(p):
        return set()
    with io.open(p, encoding="utf-8") as f:
        return set(json.load(f))


def trust(ref, store=None):
    """Доверить связку (её код можно выполнять). Возврат полного отпечатка."""
    store = _store(store)
    sha = resolve(ref, store)
    t = _trusted(store)
    if sha not in t:
        t.add(sha)
        os.makedirs(_code_dir(store), exist_ok=True)
        tmp = _trusted_path(store) + ".part"
        with io.open(tmp, "w", encoding="utf-8") as f:
            json.dump(sorted(t), f, indent=1)
        os.replace(tmp, _trusted_path(store))
    return sha


def is_trusted(ref, store=None) -> bool:
    store = _store(store)
    sha = resolve(ref, store)
    return sha in _TRUSTED_SESSION or sha in _trusted(store)


def put(target, store=None, name: str = "", note: str = "", entry: Optional[str] = None, include=(),
        trusted: bool = True):
    """Упаковать (если нужно) и положить связку в хранилище → Ref code:<sha>. Своё — доверено (trusted)."""
    from .store import Ref
    from .documents import now_iso
    store = _store(store)
    b = target if isinstance(target, CodeBundle) else pack(target, entry=entry, include=include, name=name, note=note)
    data = b.to_bytes()
    h = store.blob_put(data)
    if h != b.sha:
        raise CodeError(f"хранилище вернуло отпечаток {h[:12]}, ожидался {b.sha[:12]}")
    if not any(r.get("sha") == h for r in _index(store)):
        os.makedirs(_code_dir(store), exist_ok=True)
        with io.open(os.path.join(_code_dir(store), "index.jsonl"), "a", encoding="utf-8") as f:
            f.write(json.dumps({"sha": h, "name": name or b.name, "entry": b.entry, "api": b.api,
                                "modules": sorted(b.modules), "note": note or b.note, "created": now_iso()},
                               ensure_ascii=False) + "\n")
    if trusted:
        trust(h, store)
    return Ref("code", h)


def resolve(ref, store=None) -> str:
    """Полный отпечаток по ссылке/префиксу (по указателю хранилища и зарегистрированным связкам)."""
    sha = _sha_of(ref)
    if len(sha) == 64:
        return sha
    hits = {s for s in _REGISTERED if s.startswith(sha)}
    hits |= {r["sha"] for r in _index(store) if r["sha"].startswith(sha)} if store is not None else set()
    if len(hits) != 1:
        raise CodeError(f"ссылка code:{sha} {'неоднозначна' if hits else 'не найдена'} ({len(hits)} совпадений)")
    return hits.pop()


def get(ref, store=None) -> CodeBundle:
    """Связка по ссылке (из зарегистрированных или из блоба хранилища) — посмотреть код до доверия."""
    store_ = store if store is not None else None
    sha = _sha_of(ref)
    if len(sha) < 64:
        sha = resolve(sha, _store(store_))
    if sha in _REGISTERED:
        return _REGISTERED[sha]
    store_ = _store(store_)
    try:
        data = store_.blob_get(sha)
    except Exception as e:
        raise CodeError(f"нет связки code:{sha[:12]} в хранилище: {e}") from e
    meta = next((r for r in _index(store_) if r["sha"] == sha), {})
    b = CodeBundle.from_bytes(data, name=meta.get("name", ""), note=meta.get("note", ""))
    if b.sha != sha:
        raise CodeError(f"блоб code:{sha[:12]} повреждён (отпечаток содержимого {b.sha[:12]})")
    return b


def listing(store=None) -> List[dict]:
    """Связки хранилища: отпечаток, подпись, вход, API, модули, дата."""
    return _index(_store(store))


def register(bundle: CodeBundle, trusted: bool = False) -> str:
    """Связка в памяти процесса (пакет опыта без хранилища); trusted — доверить на этот процесс."""
    _REGISTERED[bundle.sha] = bundle
    if trusted:
        _TRUSTED_SESSION.add(bundle.sha)
    return bundle.sha


# ---------------------------------------------------------------------------------------------- загрузка
def _check_api(b: CodeBundle):
    have, want = api_version(), b.api or "0"
    if have.split(".")[0] != want.split(".")[0]:
        raise CodeError(f"{b.summary()}: связка написана под API контура {want}, платформа — {have} "
                        f"(старшая версия другая — контракт изменился, загрузка небезопасна)")
    if have != want:
        warnings.warn(f"code:{b.sha[:12]}: API контура {want}, платформа {have} (младшая версия другая)")


def _is_pkg(m: str, modules) -> bool:
    return any(x.startswith(m + ".") for x in modules)


def _mod_file(folder: str, m: str, modules) -> str:
    """Файл модуля связки в кэше: пакет (есть подмодули в связке) — <имя>/__init__.py, иначе <имя>.py."""
    base = os.path.join(folder, *m.split("."))
    return os.path.join(base, "__init__.py") if _is_pkg(m, modules) else base + ".py"


def _load_order(helpers: List[str], modules: Dict[str, str]) -> List[str]:
    """Вспомогательные модули в порядке зависимостей: импортируемый (и его пакет-родитель) исполняется раньше
    импортирующего — иначе «from beta import X» в alpha видит ещё пустой модуль beta."""
    hs, seen, out = set(helpers), set(), []

    def visit(m):
        if m in seen:
            return
        seen.add(m)
        deps = [m.rpartition(".")[0]] if "." in m else []
        deps += _imports(modules[m])
        for d in deps:
            parts = d.split(".")
            for k in range(1, len(parts) + 1):
                p = ".".join(parts[:k])
                if p in hs:
                    visit(p)
        out.append(m)

    for m in sorted(helpers, key=lambda s: (s.count("."), s)):
        visit(m)
    return out


def load(ref, store=None, trust: Optional[bool] = None):
    """Класс точки входа связки. trust=True — доверить на этот процесс; None — по списку доверенных."""
    if isinstance(ref, CodeBundle):
        b = ref
    else:
        sha = _sha_of(ref)
        b = _REGISTERED.get(sha) if len(sha) == 64 else None   # пакет опыта — без хранилища
        if b is None:
            store = _store(store)
            b = get(ref, store)
    sha = b.sha
    if trust:
        _TRUSTED_SESSION.add(sha)
    if not (sha in _TRUSTED_SESSION or sha in _trusted(store)):          # доверие — раньше кэша процесса
        raise UntrustedCodeError(f"{b.summary()} — не доверена: посмотреть code.get(ref).modules, затем "
                                 f"code.trust(ref) или code.load(ref, trust=True)")
    if sha in _LOADED:
        return _LOADED[sha]
    _check_api(b)
    folder = os.path.join(_code_dir(store), "modules", sha)
    stem, _, cls_name = b.entry.partition(":")
    helpers = [m for m in b.modules if m != stem]
    files = {m: (os.path.join(folder, stem + ".py") if m == stem else _mod_file(folder, m, helpers)) for m in b.modules}
    for m, src in b.modules.items():
        p, data = files[m], _norm(src).encode("utf-8")
        cur = None
        if os.path.exists(p):
            with io.open(p, "rb") as f:
                cur = f.read()
        if cur != data:                                                     # нет файла ИЛИ он не тот, что в связке
            os.makedirs(os.path.dirname(p), exist_ok=True)                  # (правка/порча кэша): исполняется только
            with io.open(p + ".part", "wb") as f:                           # текст с проверенным отпечатком
                f.write(data)
            os.replace(p + ".part", p)
    order = _load_order(helpers, b.modules)
    parents = sorted({m.rsplit(".", k)[0] for m in helpers for k in range(1, m.count(".") + 1)} - set(b.modules))
    names = helpers + parents                                               # parents — пакеты без __init__ в связке
    saved = {m: sys.modules.pop(m) for m in names if m in sys.modules}      # чужие одноимённые — на время загрузки
    loaded = {}
    try:
        for m in parents:                                                   # пустой пакет-родитель (пространство имён)
            pk = importlib.util.module_from_spec(importlib.machinery.ModuleSpec(m, None, is_package=True))
            sys.modules[m] = loaded[m] = pk
        for m in order:
            spec = importlib.util.spec_from_file_location(
                m, files[m], submodule_search_locations=[os.path.dirname(files[m])] if _is_pkg(m, helpers) else None)
            mod = importlib.util.module_from_spec(spec)
            sys.modules[m] = mod
            loaded[m] = mod
        for m in names:                                                     # подмодуль — атрибутом пакета (pkg.sub.f())
            if "." in m and m.rpartition(".")[0] in loaded:
                setattr(loaded[m.rpartition(".")[0]], m.rpartition(".")[2], loaded[m])
        for m in order:                                                     # по зависимостям: импортируемые раньше
            loaded[m].__spec__.loader.exec_module(loaded[m])
        uname = f"_sscode_{sha[:12]}_{stem}"
        spec = importlib.util.spec_from_file_location(uname, files[stem])
        mod = importlib.util.module_from_spec(spec)
        if b.package:
            mod.__package__ = b.package                                     # относительные импорты платформы
        sys.modules[uname] = mod
        spec.loader.exec_module(mod)
    finally:
        for m in names:                                                     # имена вспомогательных — освободить
            sys.modules.pop(m, None)
        sys.modules.update(saved)
    for m, mm in loaded.items():
        sys.modules[f"_sscode_{sha[:12]}_{m}"] = mm
    cls = getattr(mod, cls_name, None)
    if cls is None:
        raise CodeError(f"{b.summary()}: в модуле {stem} нет класса {cls_name}")
    _LOADED[sha] = cls
    return cls


def identity(cls) -> str:
    """Чей код у класса контура — в паспорт прогона: «code:<sha256>» у загруженного из хранилища, иначе
    «модуль.Класс@<sha256 исходника модуля, 16>» (встроенный/локальный контур; «?» — исходник не найден)."""
    for sha, c in _LOADED.items():
        if c is cls:
            return f"code:{sha}"
    try:
        with io.open(inspect.getsourcefile(cls), encoding="utf-8") as f:
            h = hashlib.sha256(_norm(f.read()).encode("utf-8")).hexdigest()[:16]
    except (TypeError, OSError):
        h = "?"
    return f"{cls.__module__}.{cls.__qualname__}@{h}"


# ---------------------------------------------------------------------------------------------- файлы
def sscode_bytes(b: CodeBundle) -> bytes:
    """Переносимая форма .sscode: связка (канонический JSON) + подпись + отпечаток."""
    d = {"bundle": json.loads(b.to_bytes().decode("utf-8")), "name": b.name, "note": b.note, "sha": b.sha}
    return json.dumps(d, ensure_ascii=False, indent=1).encode("utf-8")


def bundle_from_sscode(data: bytes, origin: str = ".sscode") -> CodeBundle:
    d = json.loads(data.decode("utf-8"))
    raw = json.dumps(d["bundle"], ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode("utf-8")
    b = CodeBundle.from_bytes(raw, name=d.get("name", ""), note=d.get("note", ""))
    if d.get("sha") and d["sha"] != b.sha:
        raise CodeError(f"{origin}: записанный отпечаток {d['sha'][:12]} ≠ содержимому {b.sha[:12]}")
    return b


def export(ref, path: str, store=None) -> str:
    """Связка в файл .sscode — переносимая форма."""
    b = ref if isinstance(ref, CodeBundle) else get(ref, store)
    with io.open(path, "wb") as f:
        f.write(sscode_bytes(b))
    return path


def import_file(path: str, store=None, trusted: bool = False):
    """Связка из файла .sscode в хранилище (по умолчанию НЕ доверена — чужой код) → Ref."""
    with io.open(path, "rb") as f:
        b = bundle_from_sscode(f.read(), path)
    return put(b, store, name=b.name, note=b.note, trusted=trusted)


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="Логика контуров в хранилище: исходники + хэш")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("put", help="упаковать .py и положить в хранилище"); p.add_argument("path")
    p.add_argument("--entry"); p.add_argument("--name", default=""); p.add_argument("--note", default="")
    sub.add_parser("list", help="связки хранилища")
    p = sub.add_parser("show", help="код связки"); p.add_argument("ref")
    p = sub.add_parser("trust", help="доверить связку"); p.add_argument("ref")
    p = sub.add_parser("export", help="связка в файл .sscode"); p.add_argument("ref"); p.add_argument("out")
    p = sub.add_parser("import", help="файл .sscode в хранилище (не доверена)"); p.add_argument("path")
    a = ap.parse_args(argv)
    if a.cmd == "put":
        print(put(a.path, name=a.name, note=a.note, entry=a.entry))
    elif a.cmd == "list":
        for r in listing():
            print(f"code:{r['sha'][:12]}  {r['name']}  {r['entry']}  API {r['api']}  {r['created']}")
    elif a.cmd == "show":
        b = get(a.ref)
        print(b.summary())
        for m, src in sorted(b.modules.items()):
            print(f"\n# ---- {m}.py ----\n{src}")
    elif a.cmd == "trust":
        print("доверено:", trust(a.ref))
    elif a.cmd == "export":
        print(export(a.ref, a.out))
    elif a.cmd == "import":
        print(import_file(a.path))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
