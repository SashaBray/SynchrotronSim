cmake_minimum_required(VERSION 3.10)
project(SynchrotronTracker VERSION 1.0 LANGUAGES CXX)

# --- Стандарт C++ ---
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# --- OpenMP (требуется для распараллеливания по частицам) ---
find_package(OpenMP REQUIRED)

# --- Сборка под этот процессор (опыт ускорения, docs/LIBRARY_ARCHITECTURE.md §8.27) ---
# SS_NATIVE=ON: -march=native (AVX2, FMA — компилятор сливает a·b+c в одну операцию) — быстрее, но числа
# расходятся с Python-эталоном в последних битах; эталонная сборка (по умолчанию) — бит-в-бит.
# SS_ENGINE_DIR — куда класть модуль расширения (по умолчанию synchrotronsim/; для пробной сборки — другая папка).
option(SS_NATIVE "сборка под этот процессор (-march=native, FMA): быстрее, не бит-в-бит с эталоном" OFF)
set(SS_ENGINE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/synchrotronsim" CACHE PATH "папка модуля synchrotronsim._engine")
set(SS_ARCH_FLAGS "")
if(SS_NATIVE AND NOT MSVC)
    set(SS_ARCH_FLAGS -march=native)
endif()

# --- Сборка колеса (pip install . → scikit-build-core, pyproject.toml): только модуль расширения ---
# scikit-build-core задаёт SKBUILD; исполняемые файлы (диффур, оптимизатор, сервер кольца) в колесо не входят —
# библиотека работает через synchrotronsim._engine. Расширение тогда собирается всегда.
if(DEFINED SKBUILD)
    message(STATUS "Сборка колеса (scikit-build-core, SKBUILD=${SKBUILD}): только synchrotronsim._engine")
    set(SS_BUILD_PYTHON ON CACHE BOOL "" FORCE)
    set(SS_BUILD_TOOLS OFF)
else()
    set(SS_BUILD_TOOLS ON)
endif()

# --- Бинарники ---
# Все реализации в *.h, поэтому здесь только .cpp с main().
if(SS_BUILD_TOOLS)
    add_executable(SynchrotronTracker   src/main.cpp)
    add_executable(SynchrotronOptimizer src/optimizer.cpp)
    add_executable(MatrixTracker        src/matrix_tracker_main.cpp)   # матричное ядро (matrix_core.h)

    foreach(target SynchrotronTracker SynchrotronOptimizer MatrixTracker)
        target_include_directories(${target} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
        target_link_libraries     (${target} PUBLIC OpenMP::OpenMP_CXX)

        if(MSVC)
            target_compile_options(${target} PRIVATE /W4 /openmp /O2)
        else()
            target_compile_options(${target} PRIVATE -Wall -Wextra -O3 -fopenmp ${SS_ARCH_FLAGS})
        endif()
    endforeach()
endif()

# --- Python-расширение synchrotronsim._engine (nanobind), шаг 0 docs/LIBRARY_ARCHITECTURE.md ---
# Отдельная папка сборки, чтобы не трогать кэш build/:
#   cmake -S . -B build-py -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release -DSS_BUILD_PYTHON=ON
#         -DPython_EXECUTABLE=<python.exe>
#   cmake --build build-py --target _engine
# Модуль кладётся прямо в пакет synchrotronsim/ (импорт без установки).
option(SS_BUILD_PYTHON "Собрать Python-расширение synchrotronsim._engine (nanobind)" OFF)
# Модули корня проекта, которые ставятся в колесо рядом с пакетом: ядро кольца (ring_cpp и то, что он тянет —
# ring_analysis, matrix_tracker, beam_injection, bip_matrix), аналитика (ring_matrix, ring_map, ring_response),
# коррекция и LOCO (orbit_correct, orbit_infer, loco), Тушек, ошибки установки, модель ондулятора; для опытов
# (control/) — модель возмущений (disturbance); для паспорта — facility_report и его HTML-каркас (traj_analyzer →
# matrix_traj_export → matrix_optimizer → lte_warmstart, _common). Все лёгкие при импорте (numpy, scipy, plotly
# лениво/по месту); прочие модули корня — опыты и отчёты, в колесо не входят. Ленивые импорты внутри функций тоже
# считаются: lens_field (линзы-пучки и встречный пучок в ring_cpp/ring_map), scan_field_maps (мягкий край диполей по
# карте поля — точная карта экрана, sr_trace), elegant_diag (Beam.from_sdds, датчики по .lte). Замер по факту и по
# тексту импортов — TestPackaging.
set(SS_ROOT_MODULES
    ring_cpp.py ring_analysis.py ring_matrix.py ring_map.py ring_response.py matrix_tracker.py
    beam_injection.py bip_matrix.py orbit_correct.py orbit_infer.py loco.py touschek.py errors.py undulator_sr.py
    disturbance.py facility_report.py traj_analyzer.py matrix_traj_export.py matrix_optimizer.py lte_warmstart.py
    _common.py lens_field.py scan_field_maps.py elegant_diag.py)
list(TRANSFORM SS_ROOT_MODULES PREPEND ${CMAKE_CURRENT_SOURCE_DIR}/)
# Модули undulators/ для экранов СИ опыта (control/screens, рекордеры): кладутся в site-packages/undulators — туда же,
# куда их ищет control (папка рядом с ним); сами они ставят родительскую папку в sys.path (модули корня).
# build_screens — геометрия экранов у диполей (bend_screen, цепочки диполей в карте экрана на серию).
set(SS_UND_MODULES
    screen_analysis.py screen_spectrum.py screen_multi.py undulator_field.py bend_screen.py bend_sr.py
    electron_source.py lattice_optics.py sr_trace.py build_screens.py)
list(TRANSFORM SS_UND_MODULES PREPEND ${CMAKE_CURRENT_SOURCE_DIR}/undulators/)
if(SS_BUILD_PYTHON)
    find_package(Python 3.10 COMPONENTS Interpreter Development.Module REQUIRED)
    execute_process(COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
                    OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE SS_NANOBIND_CMAKE)
    find_package(nanobind CONFIG REQUIRED PATHS "${SS_NANOBIND_CMAKE}" NO_DEFAULT_PATH)
    nanobind_add_module(_engine NB_STATIC src/py_engine.cpp)
    target_include_directories(_engine PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
    if(MINGW)
        # рантайм MinGW (libgcc, libstdc++, libgomp, winpthread) — статически: Python ≥ 3.8 не ищет
        # зависимые DLL по PATH, а модуль должен грузиться без C:\mingw64\bin в окружении.
        # OpenMP::OpenMP_CXX тянет импорт-библиотеку libgomp.dll.a, поэтому OpenMP здесь — флагом
        # драйвера: с -static он берёт libgomp.a
        target_compile_options(_engine PRIVATE -O3 -fopenmp ${SS_ARCH_FLAGS})
        target_link_options(_engine PRIVATE -fopenmp -static -static-libgcc -static-libstdc++)
    elseif(MSVC)
        target_link_libraries(_engine PRIVATE OpenMP::OpenMP_CXX)
        target_compile_options(_engine PRIVATE /openmp /O2)
    else()
        target_link_libraries(_engine PRIVATE OpenMP::OpenMP_CXX)
        target_compile_options(_engine PRIVATE -O3 -fopenmp)
    endif()
    if(DEFINED SKBUILD)
        # колесо: модуль — в пакет synchrotronsim/ колеса; рядом, на верхний уровень site-packages, — модули
        # корня проекта, на которых стоит библиотека (ring_cpp.CppRing и аналитика; замер импортов 2026-12-01).
        # Python-файлы самого пакета кладёт scikit-build-core (wheel.packages в pyproject.toml).
        install(TARGETS _engine LIBRARY DESTINATION synchrotronsim)
        install(FILES ${SS_ROOT_MODULES} DESTINATION .)
        install(FILES ${SS_UND_MODULES} DESTINATION undulators)
    else()
        set_target_properties(_engine PROPERTIES
            LIBRARY_OUTPUT_DIRECTORY ${SS_ENGINE_DIR}
            LIBRARY_OUTPUT_DIRECTORY_RELEASE ${SS_ENGINE_DIR})
    endif()
    message(STATUS "Python-расширение: ${Python_EXECUTABLE} (nanobind ${SS_NANOBIND_CMAKE})")
endif()

message(STATUS "OpenMP found: ${OpenMP_CXX_FOUND}")
if(SS_BUILD_TOOLS)
    message(STATUS "Targets: SynchrotronTracker, SynchrotronOptimizer, MatrixTracker")
endif()

# workspace/ остаётся в корне проекта; .exe находит его сам через
# findWorkspace() (см. src/main.cpp / src/optimizer.cpp).
