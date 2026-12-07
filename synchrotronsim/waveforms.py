# -*- coding: utf-8 -*-
"""Сигналы во времени — общий язык временных возбудителей опыта (инструмент 5 обзора).

Сигнал w(t), t — секунды абсолютного времени опыта (часы импульсных кикеров ядра, T/c):

    w(t) = env(t)·[Σ_i A_i·sin(2π(f_i·τ_i + ½·ḟ_i·τ_i²) + φ_i) + table(t)],   τ_i = t − t_ref,i.

  * тоны — синус, свип частоты (ḟ ≠ 0: RF-KO, деполяризатор), их суммы;
  * env — окно (t_on, подъём rise, плато flat, спад fall): линейное или «приподнятый косинус» sin²(π/2·u) —
    адиабатическое включение AC-диполя; нет окна — ≡ 1;
  * table — равномерная сетка отсчётов с линейной интерполяцией (вне сетки 0, periodic — по модулю периода):
    произвольная форма импульса и ШУМ (белый, AR(1), с заданной спектральной плотностью) — шум генерируется здесь
    и дальше это просто данные; в БД — файл отсчётов.

Где сигнал действует (ядро C++, src/matrix_ring.h: Wave, waveFromFlat — дословно та же арифметика):
  * кикер формы wave (pulsed_kickers.shape = wave, kicker_timing.wave_id): px += θx·w(τ) на [0, D], τ = T/c − delay
    — AC-диполь, свип, произвольный импульс; плюс шум от импульса к импульсу у любой формы (amp_jitter,
    time_jitter_s, jitter_seed — gauss_at, одно правило с ядром);
  * модуляция ВЧ (rf_modulation.csv или CppRing.set_rf_mod): φ ← φ + w_φ(T/c) (градусы), V ← V·(1 + w_a(T/c)).

Плоская упаковка для ядра (Wave.flat ↔ waveFromFlat):
    [n_tone, (A, f, ḟ, φ, t_ref)×n_tone, env, t_on, rise, flat, fall, n_v, t0, dt, periodic, v…].

БД (workspace/tables/waveforms.csv; строки одного wave_id складываются, окно — общее):
    wave_id; kind tone|chirp|table; amp; freq_hz; freq_end_hz; phase_deg; t_ref_s; duration_s; env none|linear|cosine;
    t_on_s; rise_s; flat_s; fall_s; samples_file; periodic; note
chirp: f → f_end за duration_s от t_ref. table: файл tables/<samples_file> (t_s;value), amp — масштаб (пусто — 1).
"""
import csv
import math
import os

import numpy as np

M64 = (1 << 64) - 1
ENV_KINDS = {"none": 0, "linear": 1, "cosine": 2}
ENV_NAMES = {v: k for k, v in ENV_KINDS.items()}
TABLES = os.path.join("workspace", "tables")
WAVE_COLS = ("wave_id", "kind", "amp", "freq_hz", "freq_end_hz", "phase_deg", "t_ref_s", "duration_s", "env",
             "t_on_s", "rise_s", "flat_s", "fall_s", "samples_file", "periodic", "note")
RFMOD_COLS = ("exp_id", "channel", "wave_id", "note")
RF_CHANNELS = ("phase_deg", "amp_rel")


# ---- безсостоятельный нормальный шум (= mc::gaussAt) -----------------------------------------------------
def splitmix64(z):
    z = (z + 0x9E3779B97F4A7C15) & M64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)


def unit_at(seed, i):
    """Равномерное (0, 1) с шагом 2⁻⁵³ — функция зерна и номера."""
    return (float(splitmix64((int(seed) ^ ((0xD1B54A32D192ED03 * (int(i) + 1)) & M64)) & M64) >> 11) + 0.5) \
        * (1.0 / 9007199254740992.0)


def gauss_at(seed, i):
    """Нормальное N(0, 1) номер i при зерне seed (Бокс–Мюллер) — то же правило, что у ядра: шум кикеров от
    импульса к импульсу одинаков у C++ и Python-эталона."""
    u1 = unit_at(seed, 2 * int(i)); u2 = unit_at(seed, 2 * int(i) + 1)
    return math.sqrt(-2.0 * math.log(u1)) * math.cos(2.0 * math.pi * u2)


# ---- сигнал ----------------------------------------------------------------------------------------------
class Wave:
    """Сигнал w(t) (см. шапку). tones — [(A, f Гц, ḟ Гц/с, φ рад, t_ref с)]; env — None | (вид 1/2, t_on, rise,
    flat, fall); table — None | (t0, dt, values, periodic)."""

    def __init__(self, tones=(), env=None, table=None):
        self.tones = [tuple(float(v) for v in t) for t in tones]
        for t in self.tones:
            if len(t) != 5:
                raise ValueError("тон — (A, f, ḟ, φ, t_ref)")
        if env is not None:
            env = (int(env[0]),) + tuple(float(v) for v in env[1:])
            if len(env) != 5 or env[0] not in (0, 1, 2):
                raise ValueError("окно — (вид 0/1/2, t_on, rise, flat, fall)")
            if env[0] == 0:
                env = None
            elif min(env[2:]) < 0:
                raise ValueError("окно: подъём/плато/спад < 0")
        self.env = env
        if table is not None:
            t0, dt, v, per = table
            v = np.ascontiguousarray(v, float)
            if v.ndim != 1:
                raise ValueError("таблица — одномерные отсчёты")
            if len(v) and not float(dt) > 0:
                raise ValueError("таблица: шаг dt должен быть > 0")
            table = (float(t0), float(dt), v, bool(per)) if len(v) else None
        self.table = table

    # -- значение (дословно Wave::operator() ядра)
    def empty(self):
        return not self.tones and self.table is None

    def envelope(self, t):
        if self.env is None:
            return 1.0
        kind, t_on, rise, flat, fall = self.env
        u = t - t_on
        if u < 0.0:
            return 0.0
        if u < rise:
            e = u / rise
        elif u <= rise + flat:
            return 1.0
        elif u < rise + flat + fall:
            e = 1.0 - (u - rise - flat) / fall
        else:
            return 0.0
        if kind == 2:
            s = math.sin(0.5 * math.pi * e)
            return s * s
        return e

    def table_at(self, t):
        if self.table is None:
            return 0.0
        t0, dt, v, per = self.table
        n = len(v)
        u = (t - t0) / dt
        if per:
            u = math.fmod(u, float(n))
            if u < 0.0:
                u = u + float(n)
            fi = math.floor(u); i = min(int(fi), n - 1)
            j = (i + 1) % n
            return float(v[i] + (v[j] - v[i]) * (u - fi))
        if not (u >= 0.0) or u > float(n - 1):
            return 0.0
        fi = math.floor(u); i = int(fi)
        if i >= n - 1:
            return float(v[n - 1])
        return float(v[i] + (v[i + 1] - v[i]) * (u - fi))

    def __call__(self, t):
        e = self.envelope(t)
        if e == 0.0:
            return 0.0
        s = 0.0
        for A, f, fd, ph, tr in self.tones:
            tau = t - tr
            s = s + A * math.sin(2.0 * math.pi * (f * tau + 0.5 * fd * tau * tau) + ph)
        if self.table is not None:
            s = s + self.table_at(t)
        return e * s

    def values(self, t):
        """Значения на массиве времён — векторно (доска: значения по оборотам серии; графики, анализ); арифметика
        та же, что у w(t)."""
        t = np.asarray(t, float)
        x = t.reshape(-1)
        s = np.zeros_like(x)
        for A, f, fd, ph, tr in self.tones:
            tau = x - tr
            s = s + A * np.sin(2.0 * math.pi * (f * tau + 0.5 * fd * tau * tau) + ph)
        if self.table is not None:
            s = s + self._table_values(x)
        if self.env is not None:
            e = self._envelope_values(x)
            s = np.where(e == 0.0, 0.0, e * s)                  # вне окна — ровно 0, как w(t)
        return s.reshape(t.shape)

    def _envelope_values(self, x):
        kind, t_on, rise, flat, fall = self.env
        u = x - t_on
        e = np.zeros_like(x)
        up = (u >= 0.0) & (u < rise)
        top = (u >= 0.0) & ~(u < rise) & (u <= rise + flat)
        down = (u >= 0.0) & ~(u < rise) & ~(u <= rise + flat) & (u < rise + flat + fall)
        e[up] = u[up] / rise
        e[down] = 1.0 - (u[down] - rise - flat) / fall
        if kind == 2:
            ramp = up | down
            e[ramp] = np.sin(0.5 * math.pi * e[ramp]) ** 2
        e[top] = 1.0
        return e

    def _table_values(self, x):
        t0, dt, v, per = self.table
        v = np.asarray(v, float)
        n = len(v)
        u = (x - t0) / dt
        if per:
            u = np.fmod(u, float(n))
            u = np.where(u < 0.0, u + float(n), u)
            fi = np.floor(u)
            i = np.minimum(fi.astype(np.int64), n - 1)
            j = (i + 1) % n
            return v[i] + (v[j] - v[i]) * (u - fi)
        out = np.zeros_like(x)
        ok = (u >= 0.0) & (u <= float(n - 1))
        uo = u[ok]
        fi = np.floor(uo)
        i = fi.astype(np.int64)
        last = i >= n - 1
        res = np.empty_like(uo)
        res[last] = v[n - 1]
        m = ~last
        im = i[m]
        res[m] = v[im] + (v[im + 1] - v[im]) * (uo[m] - fi[m])
        out[ok] = res
        return out

    # -- сборка
    def __add__(self, other):
        if other is None:
            return self
        if self.table is not None and other.table is not None:
            raise ValueError("сумма сигналов: у обоих есть таблица (одна таблица на сигнал)")
        if self.env is not None and other.env is not None and self.env != other.env:
            raise ValueError("сумма сигналов: разные окна")
        return Wave(self.tones + other.tones, self.env or other.env, self.table or other.table)

    __radd__ = __add__

    def scaled(self, k):
        k = float(k)
        tab = None if self.table is None else (self.table[0], self.table[1], self.table[2] * k, self.table[3])
        return Wave([(A * k, f, fd, ph, tr) for A, f, fd, ph, tr in self.tones], self.env, tab)

    def windowed(self, t_on, rise, flat, fall, kind="cosine"):
        """Тот же сигнал в окне (t_on, rise, flat, fall); kind — linear | cosine."""
        return Wave(self.tones, (ENV_KINDS[kind], t_on, rise, flat, fall), self.table)

    # -- упаковка для ядра
    def flat(self):
        out = [float(len(self.tones))]
        for t in self.tones:
            out.extend(t)
        out.extend(self.env if self.env is not None else (0.0, 0.0, 0.0, 0.0, 0.0))
        if self.table is None:
            out.extend((0.0, 0.0, 0.0, 0.0))
        else:
            t0, dt, v, per = self.table
            out.extend((float(len(v)), t0, dt, 1.0 if per else 0.0))
            out.extend(float(x) for x in v)
        return [float(x) for x in out]

    @classmethod
    def from_flat(cls, a):
        a = [float(x) for x in a]
        p = 0
        nt = int(a[p]); p += 1
        tones = [tuple(a[p + 5 * k: p + 5 * k + 5]) for k in range(nt)]; p += 5 * nt
        env = tuple(a[p:p + 5]); p += 5
        nv = int(a[p]); t0, dt, per = a[p + 1], a[p + 2], a[p + 3] != 0.0; p += 4
        v = a[p:p + nv]; p += nv
        if p != len(a):
            raise ValueError("сигнал: лишние числа в плоской упаковке")
        return cls(tones, env if env[0] else None, (t0, dt, v, per) if nv else None)

    def describe(self):
        parts = []
        for A, f, fd, ph, tr in self.tones:
            parts.append(f"тон A={A:g} f={f:g} Гц" + (f" ḟ={fd:g} Гц/с" if fd else "") +
                         (f" φ={math.degrees(ph):g}°" if ph else "") + (f" от {tr:g} с" if tr else ""))
        if self.table is not None:
            t0, dt, v, per = self.table
            parts.append(f"таблица {len(v)} отсч. dt={dt:g} с с {t0:g} с" + (" (периодич.)" if per else "") +
                         f", СКО {float(np.std(v)):.3g}")
        if self.env is not None:
            k, t_on, r, fl, fa = self.env
            parts.append(f"окно {ENV_NAMES[k]}: с {t_on:g} с, подъём {r:g}, плато {fl:g}, спад {fa:g} с")
        return "; ".join(parts) or "пусто"


# ---- построители ------------------------------------------------------------------------------------------
def tone(amp, freq_hz, phase_deg=0.0, t_ref=0.0):
    """A·sin(2πf(t − t_ref) + φ)."""
    return Wave([(amp, freq_hz, 0.0, math.radians(phase_deg), t_ref)])


def chirp(amp, f0, f1, duration, t_start=0.0, ramp=0.0, kind="linear"):
    """Свип частоты f0 → f1 за duration с от t_start (вне — 0; ramp — подъём и спад окна): RF-KO, деполяризатор,
    поиск резонанса. Мгновенная частота f(t) = f0 + (f1 − f0)·(t − t_start)/duration."""
    d = float(duration)
    if not d > 0:
        raise ValueError("chirp: duration > 0")
    w = Wave([(amp, f0, (float(f1) - float(f0)) / d, 0.0, t_start)])
    r = float(ramp)
    return w.windowed(t_start, r, max(0.0, d - 2 * r), r, kind)


def ac_dipole(amp, freq_hz, ramp, flat, t_on=0.0, kind="cosine", phase_deg=0.0):
    """AC-диполь: тон f_d с адиабатическим подъёмом ramp, плато flat и спадом ramp (по умолчанию «приподнятый
    косинус»). Вынужденные колебания с амплитудой ≈ θ·√(β_k·β)/(4π|ν_d − ν|) при малой расстройке; медленное
    окно не оставляет свободных колебаний после выключения."""
    return tone(amp, freq_hz, phase_deg, t_on).windowed(t_on, ramp, flat, ramp, kind)


def table(t, v, periodic=False):
    """Произвольная форма по равномерной сетке t (с) и значениям v."""
    t = np.asarray(t, float); v = np.asarray(v, float)
    if t.shape != v.shape or t.ndim != 1 or len(t) < 2:
        raise ValueError("таблица: t и v — одномерные, одной длины ≥ 2")
    dt = (t[-1] - t[0]) / (len(t) - 1)
    if not dt > 0 or np.max(np.abs(np.diff(t) - dt)) > 1e-9 * max(dt, 1e-300) + 1e-15:
        raise ValueError("таблица: сетка времени должна быть равномерной и возрастающей")
    return Wave(table=(float(t[0]), float(dt), v, periodic))


def white_noise(sigma, dt, duration, seed=0, t0=0.0):
    """Белый шум СКО sigma на сетке dt (полоса ~1/(2dt); между отсчётами — линейно)."""
    n = int(math.floor(float(duration) / float(dt))) + 1
    v = float(sigma) * np.random.default_rng(int(seed)).standard_normal(n)
    return Wave(table=(float(t0), float(dt), v, False))


def ar1_noise(sigma, corr_s, dt, duration, seed=0, t0=0.0):
    """Шум AR(1) (Орнштейн–Уленбек на сетке): СКО sigma, время корреляции corr_s; спектр лоренцев,
    S(f) ∝ 1/(1 + (2πf·τc)²). Стационарный с первого отсчёта."""
    n = int(math.floor(float(duration) / float(dt))) + 1
    rho = math.exp(-float(dt) / float(corr_s))
    g = np.random.default_rng(int(seed)).standard_normal(n)
    v = np.empty(n); v[0] = float(sigma) * g[0]
    a = float(sigma) * math.sqrt(1.0 - rho * rho)
    for i in range(1, n):
        v[i] = rho * v[i - 1] + a * g[i]
    return Wave(table=(float(t0), float(dt), v, False))


def psd_noise(freqs, psd, dt, duration, seed=0, t0=0.0, sigma=None):
    """Гауссов шум с заданной ОДНОСТОРОННЕЙ спектральной плотностью S(f) (ед²/Гц; freqs, psd — опорные точки,
    между ними линейно, вне — 0): дисперсия = ∫S df. Синтез — случайные фазы и рэлеевские амплитуды по БПФ.
    sigma — нормировать на заданное СКО по линиям сетки частот (у узкой полосы сумма S·df по сетке ≠ ∫S df).
    Спектр задан, а на сетке частот (шаг ≈ 1/duration) нет ни одной линии с S > 0 — ValueError, а не нулевой шум."""
    n = int(math.floor(float(duration) / float(dt))) + 1
    m = 1 << int(math.ceil(math.log2(max(2, n))))
    f = np.fft.rfftfreq(m, float(dt))
    S = np.interp(f, np.asarray(freqs, float), np.asarray(psd, float), left=0.0, right=0.0)
    S[0] = 0.0
    df = 1.0 / (m * float(dt))
    if not np.any(S > 0.0) and np.any(np.asarray(psd, float) > 0.0):
        raise ValueError(f"шум по спектру: на сетке частот (шаг {df:g} Гц при длительности {float(duration):g} с) нет "
                         f"линий с S > 0 — полоса уже шага; увеличьте duration")
    if sigma is not None and np.any(S > 0.0):
        S = S * (float(sigma) ** 2 / (float(np.sum(S)) * df))
    rng = np.random.default_rng(int(seed))
    # x_n = 2·Re Σ c_k e^{2πikn/m}: E|c_k|² = S·df/2 ⇒ вклад линии в дисперсию 4·(S·df/2)/2 = S·df
    c = (rng.standard_normal(len(f)) + 1j * rng.standard_normal(len(f))) * np.sqrt(S * df / 4.0)
    x = np.fft.irfft(c, m) * m
    return Wave(table=(float(t0), float(dt), np.ascontiguousarray(x[:n]), False))


def band_noise(sigma, f_lo, f_hi, dt, duration, seed=0, t0=0.0):
    """Шум с плоским спектром в полосе [f_lo, f_hi] Гц и СКО sigma."""
    S = float(sigma) ** 2 / (float(f_hi) - float(f_lo))
    eps = 1e-9 * float(f_hi)
    return psd_noise([f_lo - eps, f_lo, f_hi, f_hi + eps], [0.0, S, S, 0.0], dt, duration, seed, t0, sigma=sigma)


def spectrum(w, t0, t1, dt):
    """Односторонняя спектральная плотность сигнала на [t0, t1] (периодограмма с окном Ханна): (f, S)."""
    t = np.arange(float(t0), float(t1), float(dt))
    x = w.values(t)
    win = np.hanning(len(x))
    X = np.fft.rfft((x - x.mean()) * win)
    S = 2.0 * np.abs(X) ** 2 * float(dt) / np.sum(win ** 2)
    return np.fft.rfftfreq(len(x), float(dt)), S


# ---- БД ----------------------------------------------------------------------------------------------------
def _num(s, default=None):
    s = (s or "").strip().replace(",", ".")
    if s in ("", "-"):
        return default
    return float(s)


def _rows(name, tables=None):
    p = os.path.join(tables or TABLES, name)
    if not os.path.exists(p):
        return []
    with open(p, encoding="utf-8-sig") as f:
        return [{k.strip(): (v or "").strip() for k, v in r.items() if k} for r in csv.DictReader(f, delimiter=";")]


def read_samples(path):
    """Файл отсчётов (t_s;value) → (t, v)."""
    t, v = [], []
    with open(path, encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter=";"):
            t.append(float(r["t_s"].replace(",", "."))); v.append(float(r["value"].replace(",", ".")))
    if len(t) < 2:
        raise ValueError(f"{path}: нужно ≥ 2 отсчёта")
    return np.asarray(t), np.asarray(v)


def load_waves(tables=None):
    """waveforms.csv → {wave_id: Wave} (те же правила, что mc::readWaves ядра). Нет файла — {}."""
    out, envs = {}, {}
    for r in _rows("waveforms.csv", tables):
        wid = r.get("wave_id")
        if not wid:
            continue
        kind = (r.get("kind") or "").lower()
        A = _num(r.get("amp"), 0.0); f = _num(r.get("freq_hz"), 0.0)
        ph = (_num(r.get("phase_deg"), 0.0)) * math.pi / 180.0; tr = _num(r.get("t_ref_s"), 0.0)
        if kind in ("tone", "chirp"):
            fd = 0.0
            if kind == "chirp":
                T = _num(r.get("duration_s"), 0.0)
                if not T > 0:
                    raise ValueError(f"waveforms: у chirp {wid} duration_s должна быть > 0")
                fd = (_num(r.get("freq_end_hz"), f) - f) / T
            w = Wave([(A, f, fd, ph, tr)])
        elif kind == "table":
            fn = r.get("samples_file")
            t, v = read_samples(os.path.join(tables or TABLES, fn))
            dt = t[1] - t[0]
            if not dt > 0:
                raise ValueError(f"waveforms: таблица {fn} — шаг по времени ≤ 0")
            sc = 1.0 if (r.get("amp") or "") in ("", "-") else A
            per = (r.get("periodic") or "").lower() in ("1", "true", "yes")
            w = Wave(table=(float(t[0]), float(dt), sc * v, per))
        else:
            raise ValueError(f"waveforms: сигнал {wid} — неизвестный вид {kind!r} (tone, chirp, table)")
        if wid in out:
            if out[wid].table is not None and w.table is not None:
                raise ValueError(f"waveforms: у сигнала {wid} больше одной таблицы")
            w = Wave(out[wid].tones + w.tones, None, out[wid].table or w.table)
        en = (r.get("env") or "").lower()
        env = envs.get(wid)
        if en and en not in ("none", "-"):
            if en not in ENV_KINDS:
                raise ValueError(f"waveforms: окно {en!r} (none, linear, cosine)")
            e = (ENV_KINDS[en], _num(r.get("t_on_s"), 0.0), _num(r.get("rise_s"), 0.0), _num(r.get("flat_s"), 0.0),
                 _num(r.get("fall_s"), 0.0))
            if env is not None and env != e:
                raise ValueError(f"waveforms: у сигнала {wid} разные окна в строках")
            env = envs[wid] = e
        out[wid] = Wave(w.tones, env, w.table)
    return out


def load_rf_mod(exp_id, tables=None):
    """Модуляция ВЧ опыта: (фаза Wave | None, амплитуда Wave | None) из rf_modulation.csv (= mc::readRfMod)."""
    rows = [r for r in _rows("rf_modulation.csv", tables) if r.get("exp_id") == str(exp_id)]
    if not rows:
        return None, None
    waves = load_waves(tables)
    got = {}
    for r in rows:
        ch, wid = r.get("channel"), r.get("wave_id")
        if ch not in RF_CHANNELS:
            raise ValueError(f"rf_modulation: канал {ch!r} ({', '.join(RF_CHANNELS)})")
        if ch in got:
            raise ValueError(f"rf_modulation: два сигнала канала {ch} у опыта {exp_id}")
        if wid not in waves:
            raise ValueError(f"rf_modulation: нет сигнала {wid} в waveforms.csv")
        got[ch] = waves[wid]
    return got.get("phase_deg"), got.get("amp_rel")


def _write_rows(name, cols, rows, tables=None):
    p = os.path.join(tables or TABLES, name)
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, "") for c in cols])


def db_put_wave(wave_id, rows, tables=None):
    """Заменить строки сигнала wave_id в waveforms.csv (rows — список dict по WAVE_COLS)."""
    keep = [r for r in _rows("waveforms.csv", tables) if r.get("wave_id") != str(wave_id)]
    _write_rows("waveforms.csv", WAVE_COLS, keep + [dict(r, wave_id=str(wave_id)) for r in rows], tables)


def db_put_samples(wave_id, w, note="", tables=None):
    """Табличный сигнал w (например, шум) → файл waveforms/<wave_id>.csv + строка kind=table."""
    if w.table is None or w.tones:
        raise ValueError("db_put_samples: нужен чисто табличный сигнал")
    t0, dt, v, per = w.table
    rel = os.path.join("waveforms", f"{wave_id}.csv")
    d = os.path.join(tables or TABLES, "waveforms")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(tables or TABLES, rel), "w", encoding="utf-8", newline="") as f:
        out = csv.writer(f, delimiter=";")
        out.writerow(("t_s", "value"))
        for i, x in enumerate(v):
            out.writerow((repr(float(t0 + i * dt)), repr(float(x))))
    row = dict(kind="table", samples_file=rel.replace("\\", "/"), periodic="1" if per else "", note=note)
    if w.env is not None:
        k, t_on, r, fl, fa = w.env
        row.update(env=ENV_NAMES[k], t_on_s=repr(t_on), rise_s=repr(r), flat_s=repr(fl), fall_s=repr(fa))
    db_put_wave(wave_id, [row], tables)


def db_put_rf_mod(exp_id, channel, wave_id, note="", tables=None):
    """Модуляция ВЧ опыта: канал phase_deg | amp_rel → сигнал wave_id (wave_id пусто — снять канал)."""
    if channel not in RF_CHANNELS:
        raise ValueError(f"канал {channel!r} ({', '.join(RF_CHANNELS)})")
    keep = [r for r in _rows("rf_modulation.csv", tables)
            if not (r.get("exp_id") == str(exp_id) and r.get("channel") == channel)]
    if wave_id:
        keep.append(dict(exp_id=str(exp_id), channel=channel, wave_id=str(wave_id), note=note))
    _write_rows("rf_modulation.csv", RFMOD_COLS, keep, tables)
