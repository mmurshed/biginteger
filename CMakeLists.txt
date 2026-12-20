cmake_minimum_required(VERSION 3.16)
project(bigmath
    VERSION 13.1.0
    DESCRIPTION "Arbitrary-precision integer library with NTT multiplication and Newton division"
    LANGUAGES CXX)

# ─── language requirements ────────────────────────────────────────────────────
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)   # rely on standard C++20; library uses __uint128_t
                                # and __builtin_*_overflow which Clang/GCC provide
                                # as extensions but compile under -std=c++20

# ─── default build type ───────────────────────────────────────────────────────
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

# ─── compiler flags ───────────────────────────────────────────────────────────
# -march=native is critical: enables UMULH/CSEL optimal codegen on ARM64 and
# AVX2/BMI2 on x86. The library specifically targets it. Without it, the
# Karatsuba leaf and NTT butterfly regress noticeably.
option(BIGMATH_NATIVE_OPTIMIZATION "Optimize Release builds for the build CPU" ON)
if(BIGMATH_NATIVE_OPTIMIZATION AND NOT CMAKE_CXX_FLAGS_RELEASE MATCHES "march=")
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
        set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -O3 -march=native -DNDEBUG")
    endif()
endif()

# ─── options ──────────────────────────────────────────────────────────────────
option(BIGMATH_BUILD_TESTS "Build correctness and performance tests" ON)
option(BIGMATH_BUILD_SHARED "Also build a shared-library variant" OFF)

# Explicit profiles keep the library and its installed headers on the same
# thresholds even when a compatible consumer uses a different compiler.
set(BIGMATH_PLATFORM_PROFILE "" CACHE STRING
    "Dispatch profile header (absolute path), none for defaults, empty for auto-selection")
if(NOT BIGMATH_PLATFORM_PROFILE STREQUAL "")
    set(BIGMATH_PROFILE_INCLUDE "${CMAKE_CURRENT_BINARY_DIR}/profile-include")
    set(BIGMATH_PROFILE_HEADER "${BIGMATH_PROFILE_INCLUDE}/biginteger/build/PackagedPlatform.h")
    if(BIGMATH_PLATFORM_PROFILE STREQUAL "none")
        configure_file(cmake/DefaultPlatform.h "${BIGMATH_PROFILE_HEADER}" COPYONLY)
    else()
        configure_file("${BIGMATH_PLATFORM_PROFILE}" "${BIGMATH_PROFILE_HEADER}" COPYONLY)
    endif()
endif()

# ─── library target ───────────────────────────────────────────────────────────
file(GLOB_RECURSE BIGMATH_SOURCES CONFIGURE_DEPENDS src/*.cpp bigdecimal/*.cpp)
file(GLOB_RECURSE BIGMATH_HEADERS CONFIGURE_DEPENDS include/biginteger/*.h include/bigdecimal/*.h)

find_package(Threads REQUIRED)

add_library(bigmath STATIC ${BIGMATH_SOURCES} ${BIGMATH_HEADERS})
add_library(bigmath::bigmath ALIAS bigmath)

target_include_directories(bigmath
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>)

target_compile_features(bigmath PUBLIC cxx_std_20)
target_link_libraries(bigmath PUBLIC Threads::Threads)
if(DEFINED BIGMATH_PROFILE_HEADER)
    target_include_directories(bigmath PUBLIC $<BUILD_INTERFACE:${BIGMATH_PROFILE_INCLUDE}>)
    target_compile_definitions(bigmath PUBLIC BIGMATH_PACKAGED_PLATFORM)
endif()

# Floating-point AVX2/FMA transform product (x86-64 with AVX2+FMA only).
# Its exact-error products need the multiply rounded on its own.
option(BIGMATH_AVX2_NTT "Use the AVX2/FMA floating-point NTT product where the target supports it" ON)
if(NOT BIGMATH_AVX2_NTT)
    target_compile_definitions(bigmath PUBLIC BIGMATH_AVX2_NTT=0)
endif()
set_source_files_properties(src/algorithms/multiplication/NTTMultiplicationAvx2.cpp
    PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")

# Shared library variant (optional; mirrors object code).
if(BIGMATH_BUILD_SHARED)
    add_library(bigmath_shared SHARED ${BIGMATH_SOURCES} ${BIGMATH_HEADERS})
    add_library(bigmath::bigmath_shared ALIAS bigmath_shared)
    target_include_directories(bigmath_shared
        PUBLIC
            $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
            $<INSTALL_INTERFACE:include>)
    target_compile_features(bigmath_shared PUBLIC cxx_std_20)
    target_link_libraries(bigmath_shared PRIVATE Threads::Threads)
    if(DEFINED BIGMATH_PROFILE_HEADER)
        target_include_directories(bigmath_shared PUBLIC $<BUILD_INTERFACE:${BIGMATH_PROFILE_INCLUDE}>)
        target_compile_definitions(bigmath_shared PUBLIC BIGMATH_PACKAGED_PLATFORM)
    endif()
    set_target_properties(bigmath_shared PROPERTIES
        OUTPUT_NAME bigmath
        SOVERSION ${PROJECT_VERSION_MAJOR}
        VERSION ${PROJECT_VERSION})
endif()

# ─── tests ────────────────────────────────────────────────────────────────────
if(BIGMATH_BUILD_TESTS)
    enable_testing()

    function(bigmath_add_test name source)
        add_executable(${name} ${source})
        target_link_libraries(${name} PRIVATE bigmath::bigmath)
        add_test(NAME ${name} COMMAND ${name})
    endfunction()

    # Correctness harnesses
    bigmath_add_test(mult_correctness tests/mult_correctness.cpp)
    bigmath_add_test(div_correctness  tests/div_correctness.cpp)

    # Aggregated unit-test binary (one TU per area, single REGISTER_TEST registry)
    file(GLOB BIGMATH_UNIT_TEST_SOURCES CONFIGURE_DEPENDS tests/unit/*.cpp)
    add_executable(unit_tests ${BIGMATH_UNIT_TEST_SOURCES})
    target_link_libraries(unit_tests PRIVATE bigmath::bigmath)
    target_include_directories(unit_tests PRIVATE tests/unit)
    add_test(NAME unit_tests COMMAND unit_tests)

    # Compile the real pool against a controllable clock for the prewarm test.
    # All other targets exercise the production clock.
    add_executable(pool_temperature tests/pool_temperature.cpp tests/unit/test_main.cpp src/common/Parallel.cpp)
    target_include_directories(pool_temperature PRIVATE include tests/unit)
    target_link_libraries(pool_temperature PRIVATE Threads::Threads)
    target_compile_definitions(pool_temperature PRIVATE BIGMATH_TEST_POOL_CLOCK)
    add_test(NAME pool_temperature COMMAND pool_temperature)
    set_tests_properties(pool_temperature PROPERTIES TIMEOUT 30)

    # Performance harnesses (no `add_test` because they print, not assert)
    add_executable(multperf_simple tests/multperf_simple.cpp)
    target_link_libraries(multperf_simple PRIVATE bigmath::bigmath)

    add_executable(dispatch_tuner tests/performance/dispatch_tuner.cpp)
    target_link_libraries(dispatch_tuner PRIVATE bigmath::bigmath)

    add_executable(toom_higher_bench tests/performance/toom_higher_bench.cpp)
    target_link_libraries(toom_higher_bench PRIVATE bigmath::bigmath)

    add_executable(mul_xl_bench tests/performance/mul_xl_bench.cpp)
    target_link_libraries(mul_xl_bench PRIVATE bigmath::bigmath)

    add_executable(division_balanced_bench tests/performance/division_balanced_bench.cpp)
    target_link_libraries(division_balanced_bench PRIVATE bigmath::bigmath)

    add_executable(division_shape_bench tests/performance/division_shape_bench.cpp)
    target_link_libraries(division_shape_bench PRIVATE bigmath::bigmath)

    add_executable(division_floor_probe tests/performance/division_floor_probe.cpp)
    target_link_libraries(division_floor_probe PRIVATE bigmath::bigmath)

    add_executable(tostring_bench tests/performance/tostring_bench.cpp)
    target_link_libraries(tostring_bench PRIVATE bigmath::bigmath)

    add_executable(equality_bench tests/performance/equality_bench.cpp)
    target_link_libraries(equality_bench PRIVATE bigmath::bigmath)

    add_executable(comparison_bench tests/performance/comparison_bench.cpp)
    target_link_libraries(comparison_bench PRIVATE bigmath::bigmath)

    add_executable(parallel_add_sub_bench tests/performance/parallel_add_sub_bench.cpp)
    target_link_libraries(parallel_add_sub_bench PRIVATE bigmath::bigmath)

    add_executable(mfa_correctness tests/performance/mfa_correctness.cpp)
    target_link_libraries(mfa_correctness PRIVATE bigmath::bigmath)

    add_executable(mfa_roundtrip tests/performance/mfa_roundtrip.cpp)
    target_link_libraries(mfa_roundtrip PRIVATE bigmath::bigmath)
    # Registered as a test: the MFA band sits above every other correctness
    # harness's sizes, so an MFA-only bug is invisible without this (the
    # daaf3f4 inverse-twiddle ordering bug shipped and stayed latent for 12
    # days exactly this way).
    add_test(NAME mfa_roundtrip COMMAND mfa_roundtrip)

    add_executable(mfa_dft_check tests/performance/mfa_dft_check.cpp)
    target_link_libraries(mfa_dft_check PRIVATE bigmath::bigmath)

    # Interactive calculator REPL (not registered as a ctest target).
    add_executable(calculator calculator/calculator.cpp)
    target_link_libraries(calculator PRIVATE bigmath::bigmath)

    add_executable(divperf_simple tests/divperf_simple.cpp)
    target_link_libraries(divperf_simple PRIVATE bigmath::bigmath)

    # regression_bench.cpp is an ad-hoc, uncommitted scratch bench; only wire it
    # up when it's actually present so a clean checkout (CI) still configures.
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/performance/regression_bench.cpp")
        add_executable(regression_bench tests/performance/regression_bench.cpp)
        target_link_libraries(regression_bench PRIVATE bigmath::bigmath)
    endif()

    # BigDecimal performance bench
    add_executable(bigdecimal_perf tests/bigdecimal_perf.cpp)
    target_link_libraries(bigdecimal_perf PRIVATE bigmath::bigmath)

    # Split benchmark suite — dataset gen + BigMath run (GMP run added below).
    # Primary interface is tests/performance/benchsuite/run_benchmark.sh, which
    # configures and builds these targets before measuring.
    set(BENCHSUITE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/tests/performance/benchsuite)
    add_executable(bench_gen_dataset ${BENCHSUITE_DIR}/gen_dataset.cpp)
    target_include_directories(bench_gen_dataset PRIVATE ${BENCHSUITE_DIR})

    add_executable(bench_run_bigmath ${BENCHSUITE_DIR}/run_bigmath.cpp)
    target_link_libraries(bench_run_bigmath PRIVATE bigmath::bigmath)
    target_include_directories(bench_run_bigmath PRIVATE ${BENCHSUITE_DIR})

    # GMP-comparison bench (requires libgmp)
    find_library(GMP_LIBRARY gmp)
    find_path(GMP_INCLUDE_DIR gmp.h)
    if(GMP_LIBRARY AND GMP_INCLUDE_DIR)
        add_executable(number_theory_vs_gmp tests/performance/number_theory_vs_gmp.cpp)
        target_link_libraries(number_theory_vs_gmp PRIVATE bigmath::bigmath ${GMP_LIBRARY})
        target_include_directories(number_theory_vs_gmp PRIVATE ${GMP_INCLUDE_DIR})

        add_executable(bench_vs_gmp tests/performance/bench_vs_gmp.cpp)
        target_link_libraries(bench_vs_gmp PRIVATE bigmath::bigmath ${GMP_LIBRARY})

        # Division basecase sweep. The plain target runs the default
        # basecase; each _bz<N> variant links its own copy of the library
        # built with that basecase, so the bench and the library agree on
        # one definition of the (inline) BZ code. Both basecase macros are set:
        # BIGMATH_DC_DIV_THRESHOLD is the one 64-bit limbs read (default 64),
        # BIGMATH_BZ_RECURSION_THRESHOLD the legacy 32-in-64 layout's (128).
        # The list leaves out both defaults, so no variant repeats the plain
        # target. Variants are EXCLUDE_FROM_ALL: build them by name.
        set(DIVISION_BASECASE_BENCH ${CMAKE_CURRENT_SOURCE_DIR}/tests/performance/division_basecase_bench.cpp)
        if(EXISTS ${DIVISION_BASECASE_BENCH})
            add_executable(division_basecase_bench ${DIVISION_BASECASE_BENCH})
            target_link_libraries(division_basecase_bench PRIVATE bigmath::bigmath ${GMP_LIBRARY})
            target_include_directories(division_basecase_bench PRIVATE ${GMP_INCLUDE_DIR})
            foreach(BZ_BASECASE 32 48 96 192)
                add_library(bigmath_bz${BZ_BASECASE} STATIC EXCLUDE_FROM_ALL ${BIGMATH_SOURCES} ${BIGMATH_HEADERS})
                target_include_directories(bigmath_bz${BZ_BASECASE} PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
                target_compile_features(bigmath_bz${BZ_BASECASE} PUBLIC cxx_std_20)
                target_compile_definitions(bigmath_bz${BZ_BASECASE} PUBLIC
                    BIGMATH_DC_DIV_THRESHOLD=${BZ_BASECASE}
                    BIGMATH_BZ_RECURSION_THRESHOLD=${BZ_BASECASE})
                add_executable(division_basecase_bench_bz${BZ_BASECASE} EXCLUDE_FROM_ALL ${DIVISION_BASECASE_BENCH})
                target_link_libraries(division_basecase_bench_bz${BZ_BASECASE} PRIVATE bigmath_bz${BZ_BASECASE} ${GMP_LIBRARY})
                target_include_directories(division_basecase_bench_bz${BZ_BASECASE} PRIVATE ${GMP_INCLUDE_DIR})
            endforeach()
        endif()

        add_executable(single_thread_bench tests/performance/single_thread_bench.cpp)
        target_link_libraries(single_thread_bench PRIVATE bigmath::bigmath ${GMP_LIBRARY})
        target_include_directories(single_thread_bench PRIVATE ${GMP_INCLUDE_DIR})

        add_executable(small_ops_vs_gmp tests/performance/small_ops_vs_gmp.cpp)
        target_link_libraries(small_ops_vs_gmp PRIVATE bigmath::bigmath ${GMP_LIBRARY})
        target_include_directories(small_ops_vs_gmp PRIVATE ${GMP_INCLUDE_DIR})

        add_executable(division_handoff_bench tests/performance/division_handoff_bench.cpp)
        target_link_libraries(division_handoff_bench PRIVATE bigmath::bigmath ${GMP_LIBRARY})
        target_include_directories(division_handoff_bench PRIVATE ${GMP_INCLUDE_DIR})

        add_executable(mfa_vs_gmp_check tests/performance/mfa_vs_gmp_check.cpp)
        target_link_libraries(mfa_vs_gmp_check PRIVATE bigmath::bigmath ${GMP_LIBRARY})
        target_include_directories(mfa_vs_gmp_check PRIVATE ${GMP_INCLUDE_DIR})

        # Raw-limb (mpz_import/export) MFA-band probe; pre-merge gate for any
        # change touching the MFA pipeline (mem_pass_fusion.md protocol).
        add_executable(mfa_mul_gmp_probe tests/performance/mfa_mul_gmp_probe.cpp)
        target_link_libraries(mfa_mul_gmp_probe PRIVATE bigmath::bigmath ${GMP_LIBRARY})
        target_include_directories(mfa_mul_gmp_probe PRIVATE ${GMP_INCLUDE_DIR})
        target_include_directories(bench_vs_gmp PRIVATE ${GMP_INCLUDE_DIR})

        add_executable(division_half_reciprocal_probe EXCLUDE_FROM_ALL tests/performance/division_half_reciprocal_probe.cpp)
        target_link_libraries(division_half_reciprocal_probe PRIVATE bigmath::bigmath ${GMP_LIBRARY})
        target_include_directories(division_half_reciprocal_probe PRIVATE ${GMP_INCLUDE_DIR})

        add_executable(bench_run_gmp ${BENCHSUITE_DIR}/run_gmp.cpp)
        target_link_libraries(bench_run_gmp PRIVATE ${GMP_LIBRARY})
        target_include_directories(bench_run_gmp PRIVATE ${BENCHSUITE_DIR} ${GMP_INCLUDE_DIR})

        find_library(FLINT_LIBRARY flint)
        find_path(FLINT_INCLUDE_DIR flint/fmpz.h)
        if(FLINT_LIBRARY AND FLINT_INCLUDE_DIR)
            foreach(benchmark IN ITEMS chinese_remainder_vs_flint rational_reconstruction_vs_flint)
                add_executable(${benchmark} EXCLUDE_FROM_ALL tests/performance/${benchmark}.cpp)
                target_link_libraries(${benchmark} PRIVATE bigmath::bigmath ${FLINT_LIBRARY} ${GMP_LIBRARY})
                target_include_directories(${benchmark} SYSTEM PRIVATE ${FLINT_INCLUDE_DIR} ${GMP_INCLUDE_DIR})
            endforeach()
        endif()
    else()
        message(STATUS "GMP not found; bench_vs_gmp target skipped")
    endif()
endif()

# ─── install ──────────────────────────────────────────────────────────────────
include(GNUInstallDirs)
install(TARGETS bigmath
    EXPORT bigmath-targets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY include/biginteger DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(DIRECTORY include/bigdecimal DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES LICENSE DESTINATION ${CMAKE_INSTALL_DATADIR}/bigmath)
if(DEFINED BIGMATH_PROFILE_HEADER)
    install(FILES "${BIGMATH_PROFILE_HEADER}" DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/biginteger/build)
endif()

# Export so `find_package(bigmath)` works against an installed prefix
# (README/BUILDING document this consumption path).
install(EXPORT bigmath-targets
    FILE bigmath-targets.cmake
    NAMESPACE bigmath::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/bigmath)

include(CMakePackageConfigHelpers)
write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/bigmath-config-version.cmake
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion)
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/bigmath-config.cmake
    [=[include(CMakeFindDependencyMacro)
find_dependency(Threads)
include("${CMAKE_CURRENT_LIST_DIR}/bigmath-targets.cmake")
]=])
install(FILES
    ${CMAKE_CURRENT_BINARY_DIR}/bigmath-config.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/bigmath-config-version.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/bigmath)
