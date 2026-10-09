cmake_minimum_required(VERSION 3.24)
project(cm2-cw-messenger VERSION 0.1)

# ===== EXTERNAL LIBRARIES SETUP =====

set(EXTERNAL_INSTALL_DIR "${CMAKE_CURRENT_BINARY_DIR}/install")

include(FetchContent)

# ----- QD -----
FetchContent_Declare(
    src_qd
    URL "https://github.com/BL-highprecision/QD/archive/refs/tags/v2.3.24.tar.gz"
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
)
FetchContent_MakeAvailable(src_qd)

set(QD_LIBRARY     "${EXTERNAL_INSTALL_DIR}/lib/libqd.a")
set(QD_INCLUDE_DIR "${EXTERNAL_INSTALL_DIR}/include")

file(MAKE_DIRECTORY "${QD_INCLUDE_DIR}")  # DEV: for CMake target

# DEV: see QD install instructions
add_custom_command(
    OUTPUT "${QD_LIBRARY}"
    COMMAND autoreconf -i
    COMMAND ./configure --prefix="${EXTERNAL_INSTALL_DIR}" --enable-static --disable-shared --disable-fortran
    COMMAND make
    COMMAND make install
    WORKING_DIRECTORY "${src_qd_SOURCE_DIR}"
    COMMENT "Building QD library via Autotools..."
)
add_custom_target(build_qd_target DEPENDS "${QD_LIBRARY}")

add_library(lib_qd STATIC IMPORTED GLOBAL)
add_dependencies(lib_qd build_qd_target)

set_target_properties(lib_qd PROPERTIES
    IMPORTED_LOCATION "${QD_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${QD_INCLUDE_DIR}"
)

target_link_libraries(lib_qd INTERFACE m)  # DEV: math library

# ----- ... -----

# ===== BUILD PROJECT =====
configure_file(config.h.in config.h)

add_executable(hw cm2-cw-messenger.cpp)
target_include_directories(hw PRIVATE "${PROJECT_BINARY_DIR}")

add_executable(test_qd test_qd.cpp)
target_link_libraries(test_qd PRIVATE lib_qd)
