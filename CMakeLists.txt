cmake_minimum_required(VERSION 3.24)
project(cm2-cw-messenger VERSION 0.1 LANGUAGES CXX Fortran)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ===== EXTERNAL LIBRARIES SETUP =====

set(EXTERNAL_INSTALL_DIR "${CMAKE_CURRENT_BINARY_DIR}/install")

include(FetchContent)
set(FETCHCONTENT_QUIET OFF)

# ----- QD -----
message(STATUS "Fetching QD library...")
FetchContent_Declare(
    src_qd
    URL "https://github.com/BL-highprecision/QD/archive/refs/tags/v2.3.24.tar.gz"
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
)
FetchContent_MakeAvailable(src_qd)

set(QD_LIBRARY     "${EXTERNAL_INSTALL_DIR}/lib/libqd.a")
set(QD_INCLUDE_DIR "${EXTERNAL_INSTALL_DIR}/include")

file(MAKE_DIRECTORY "${QD_INCLUDE_DIR}")  # DEV: for CMake target

# Install only the QD library and headers. The top-level Makefile builds a PDF.
add_custom_command(
    OUTPUT "${QD_LIBRARY}"
    COMMAND autoreconf -i
    COMMAND ./configure "--prefix=${EXTERNAL_INSTALL_DIR}" --enable-static --disable-shared --disable-fortran
    COMMAND make -C src install
    COMMAND make -C include install
    WORKING_DIRECTORY "${src_qd_SOURCE_DIR}"
    COMMENT "Building QD library via Autotools..."
    VERBATIM
)
add_custom_target(build_qd_target DEPENDS "${QD_LIBRARY}")

add_library(lib_qd STATIC IMPORTED GLOBAL)
add_dependencies(lib_qd build_qd_target)

set_target_properties(lib_qd PROPERTIES
    IMPORTED_LOCATION "${QD_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${QD_INCLUDE_DIR}"
)

target_link_libraries(lib_qd INTERFACE m)  # DEV: math library

# ----- SOFA -----
message(STATUS "Fetching SOFA library...")
FetchContent_Declare(
    src_sofa
    URL "https://www.iausofa.org/s/sofa_c-20231011tar.gz"
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
)
FetchContent_MakeAvailable(src_sofa)

set(SOFA_LIBRARY     "${EXTERNAL_INSTALL_DIR}/lib/libsofa_c.a")
set(SOFA_INCLUDE_DIR "${EXTERNAL_INSTALL_DIR}/include")

file(MAKE_DIRECTORY "${SOFA_INCLUDE_DIR}")  # DEV: for CMake target

# DEV: see SOFA install instructions
add_custom_command(
    OUTPUT "${SOFA_LIBRARY}"
    COMMAND make 
    COMMAND make INSTALL_DIR="${EXTERNAL_INSTALL_DIR}" install
    WORKING_DIRECTORY "${src_sofa_SOURCE_DIR}/20231011/c/src"  # NOTICE
    COMMENT "Building SOFA library via their Makefile..."
)
add_custom_target(build_sofa_target DEPENDS "${SOFA_LIBRARY}")

add_library(lib_sofa STATIC IMPORTED GLOBAL)
add_dependencies(lib_sofa build_sofa_target)

set_target_properties(lib_sofa PROPERTIES
    IMPORTED_LOCATION "${SOFA_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${SOFA_INCLUDE_DIR}"
)

# ----- CSPICE -----
message(STATUS "Fetching CSPICE library...")
FetchContent_Declare(
    src_cspice
    URL "https://naif.jpl.nasa.gov/pub/naif/toolkit//C/PC_Linux_GCC_64bit/packages/cspice.tar.Z"
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
)
FetchContent_MakeAvailable(src_cspice)  

set(CSPICE_LIBRARY     "${EXTERNAL_INSTALL_DIR}/lib/cspice.a")  # WARN: prefix lib ommited...
set(CSPICE_INCLUDE_DIR "${EXTERNAL_INSTALL_DIR}/include")

add_custom_command(
    OUTPUT "${CSPICE_LIBRARY}"
	COMMAND ${CMAKE_COMMAND} -E copy_directory_if_different 
			"${src_cspice_SOURCE_DIR}/lib"
			"${EXTERNAL_INSTALL_DIR}/lib" 
    COMMAND ${CMAKE_COMMAND} -E copy_directory_if_different
            "${src_cspice_SOURCE_DIR}/include"
            "${EXTERNAL_INSTALL_DIR}/include/cspice"
    COMMENT "Move CSPICE prebuilt library..."
)
add_custom_target(prepare_cspice_target DEPENDS "${CSPICE_LIBRARY}")

add_library(lib_cspice STATIC IMPORTED GLOBAL)
add_dependencies(lib_cspice prepare_cspice_target)
set_target_properties(lib_cspice PROPERTIES
    IMPORTED_LOCATION "${CSPICE_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${CSPICE_INCLUDE_DIR}"
)

# ----- SHTOOLS -----
message(STATUS "Fetching SHTOOLS Fortran library...")

# FetchContent_Declare(
#    src_shtools
#    GIT_REPOSITORY https://github.com/shtools/shtools
#    GIT_TAG        v4.14.1
#    GIT_SHALLOW    TRUE
#    GIT_PROGRESS   TRUE
# )

FetchContent_Declare(
	src_shtools
	URL "https://github.com/SHTOOLS/SHTOOLS/releases/download/v4.14.1/SHTOOLS-4.14.1.tar.gz"
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
)
FetchContent_MakeAvailable(src_shtools)

set(SHTOOLS_LIBRARY     "${EXTERNAL_INSTALL_DIR}/lib/libSHTOOLS.a")
set(SHTOOLS_INCLUDE_DIR "${EXTERNAL_INSTALL_DIR}/include")
file(MAKE_DIRECTORY "${SHTOOLS_INCLUDE_DIR}")

add_custom_command(
    OUTPUT  "${SHTOOLS_LIBRARY}"
    COMMAND make fortran F95=${CMAKE_Fortran_COMPILER}
    COMMAND make install PREFIX=${EXTERNAL_INSTALL_DIR}
    WORKING_DIRECTORY "${src_shtools_SOURCE_DIR}"
    COMMENT "Building SHTOOLS..."
    # VERBATIM
)

add_custom_target(shtools_build DEPENDS "${SHTOOLS_LIBRARY}")

# WARN: dependencies of SHTOOLS...
find_package(BLAS REQUIRED)
find_package(LAPACK REQUIRED)
find_package(PkgConfig REQUIRED)
pkg_check_modules(FFTW3 REQUIRED IMPORTED_TARGET fftw3)

add_library(SHTOOLS::SHTOOLS STATIC IMPORTED GLOBAL)  # TODO: add to rest code NAMESPACE::TARGET notaton
set_target_properties(SHTOOLS::SHTOOLS PROPERTIES
    IMPORTED_LOCATION "${SHTOOLS_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${SHTOOLS_INCLUDE_DIR}"
)
add_dependencies(SHTOOLS::SHTOOLS shtools_build)

target_link_libraries(SHTOOLS::SHTOOLS INTERFACE
    PkgConfig::FFTW3
    ${LAPACK_LIBRARIES}
    ${BLAS_LIBRARIES}
    gfortran
)

# ===== BUILD PROJECT =====

# TEST

add_executable(test_qd test/test_qd.cpp)
target_link_libraries(test_qd PRIVATE lib_qd)

add_executable(test_sofa test/test_sofa.cpp)
target_link_libraries(test_sofa PRIVATE lib_sofa)

add_executable(test_cspice test/test_cspice.cpp)
target_link_libraries(test_cspice PRIVATE lib_cspice)

add_executable(test_cubic_spline test/test_cubic_spline.cpp interpolation/cubic_spline.cpp)
target_include_directories(test_cubic_spline PRIVATE
	${CMAKE_CURRENT_SOURCE_DIR}
)

add_executable(test_rk8 test/test_rk8.cpp ode/rk8.cpp)
target_include_directories(test_rk8 PRIVATE
	${CMAKE_CURRENT_SOURCE_DIR}
)

add_executable(test_cholesky test/test_cholesky.cpp)
target_include_directories(test_cholesky PRIVATE
	${CMAKE_CURRENT_SOURCE_DIR}
)

# MODULES

add_library(math math/vec_ops.cpp)
target_include_directories(math PRIVATE
	${CMAKE_CURRENT_SOURCE_DIR}
)

add_library(mercury_grav_potencial
	messenger/mercury_grav.cpp
	messenger/external/grav.cpp
)
target_include_directories(mercury_grav_potencial PRIVATE
	${CMAKE_CURRENT_SOURCE_DIR}
)
target_link_libraries(mercury_grav_potencial
	PRIVATE SHTOOLS::SHTOOLS
)

add_library(messenger_model messenger/model.cpp)
target_include_directories(messenger_model PRIVATE
	${CMAKE_CURRENT_SOURCE_DIR}
)
target_link_libraries(messenger_model PRIVATE math lib_cspice mercury_grav_potencial)

add_library(dsn_data resources/dsn.cpp)
target_include_directories(dsn_data PRIVATE
	${CMAKE_CURRENT_SOURCE_DIR}
)
target_link_libraries(dsn_data PRIVATE lib_sofa lib_qd)

add_library(lighttime lighttime/equation.cpp interpolation/cubic_spline.cpp)
target_include_directories(lighttime PRIVATE
	${CMAKE_CURRENT_SOURCE_DIR}
)
target_link_libraries(lighttime PRIVATE math)

add_library(doppler messenger/doppler.cpp)
target_include_directories(doppler PRIVATE
	${CMAKE_CURRENT_SOURCE_DIR}
)
# target_link_libraries(doppler PRIVATE messenger)

# STAGES

add_executable(stage1_calculate_orbit stage1_calculate_orbit.cpp ode/rk8.cpp)
target_link_libraries(stage1_calculate_orbit PRIVATE lib_cspice messenger_model math)
target_include_directories(stage1_calculate_orbit PRIVATE
	${CMAKE_CURRENT_SOURCE_DIR}
)

add_executable(stage2_solve_lte
    stage2_solve_lte.cpp
    ode/rk8.cpp
    interpolation/cubic_spline.cpp
)
target_include_directories(stage2_solve_lte PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
)
target_link_libraries(stage2_solve_lte PRIVATE
	dsn_data
	lighttime
    messenger_model
    math
    lib_cspice
    lib_sofa
    lib_qd
)

add_executable(stage3_compute_f2
    stage3_compute_f2.cpp
    ode/rk8.cpp
    interpolation/cubic_spline.cpp
)
target_include_directories(stage3_compute_f2 PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
)
target_link_libraries(stage3_compute_f2 PRIVATE
	doppler
	dsn_data
	lighttime
    messenger_model
    math
    lib_cspice
    lib_sofa
    lib_qd
)

# add_executable(fake_main_to_build_shtools messenger/mercury_grav.cpp messenger/external/grav.cpp)
# target_include_directories(fake_main_to_build_shtools PRIVATE
#    ${CMAKE_CURRENT_SOURCE_DIR}
#)
# target_link_libraries(fake_main_to_build_shtools PRIVATE SHTOOLS::SHTOOLS)

add_executable(test_jacobian_approx test/test_jacobian_approx.cpp ode/rk8.cpp)
target_include_directories(test_jacobian_approx PRIVATE
	${CMAKE_CURRENT_SOURCE_DIR}
)
target_link_libraries(test_jacobian_approx PRIVATE
	doppler
	dsn_data
	lighttime
    messenger_model
    math
    lib_cspice
    lib_sofa
    lib_qd
)

add_executable(test_isochronic test/test_isochronic.cpp ode/rk8.cpp)
target_include_directories(test_isochronic PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(test_isochronic PRIVATE messenger_model lighttime math lib_cspice)

set_source_files_properties(stage4_run_gls.cpp PROPERTIES
    COMPILE_OPTIONS "-g;-O0"
)
add_executable(stage4_run_gls
	stage4_run_gls.cpp 
    ode/rk8.cpp
    interpolation/cubic_spline.cpp
)
target_include_directories(stage4_run_gls PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(stage4_run_gls PRIVATE 
	doppler
	dsn_data
	lighttime
    messenger_model
    math
    lib_cspice
    lib_sofa
    lib_qd
)
