cmake_minimum_required(VERSION 3.16)

project(libc_SEM LANGUAGES C)

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

find_package(OpenMP REQUIRED COMPONENTS C)

find_package(MPI QUIET COMPONENTS C)

find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
  pkg_check_modules(FFTW3 QUIET IMPORTED_TARGET fftw3)
endif()

if(NOT TARGET PkgConfig::FFTW3)
  find_path(FFTW3_INCLUDE_DIR
    NAMES fftw3.h
  )
  find_library(FFTW3_LIBRARY
    NAMES fftw3
  )

  if(NOT FFTW3_INCLUDE_DIR OR NOT FFTW3_LIBRARY)
    message(FATAL_ERROR "FFTW3 was not found. Install the FFTW3 development package or make it discoverable to CMake.")
  endif()

  add_library(FFTW3::FFTW3 UNKNOWN IMPORTED)
  set_target_properties(FFTW3::FFTW3 PROPERTIES
    IMPORTED_LOCATION "${FFTW3_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${FFTW3_INCLUDE_DIR}"
  )
endif()

file(GLOB SEM2D_SOURCES CONFIGURE_DEPENDS
  "${CMAKE_CURRENT_SOURCE_DIR}/src/*.c"
)

add_executable(sem2d ${SEM2D_SOURCES})

target_include_directories(sem2d
  PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/include"
)

get_filename_component(C_COMPILER_BASENAME "${CMAKE_C_COMPILER}" NAME)
string(TOLOWER "${C_COMPILER_BASENAME}" C_COMPILER_BASENAME_LOWER)

if(MPI_FOUND)
  target_link_libraries(sem2d PRIVATE MPI::MPI_C)
elseif(C_COMPILER_BASENAME_LOWER MATCHES ".*mpicc.*")
  message(STATUS "MPI was not found via CMake, using the MPI compiler wrapper ${CMAKE_C_COMPILER}.")
else()
  message(FATAL_ERROR
    "MPI was not found. Configure with an MPI compiler wrapper, for example "
    "`cmake -S . -B build -DCMAKE_C_COMPILER=mpicc`, or install an MPI development package discoverable by CMake."
  )
endif()

target_compile_options(sem2d
  PRIVATE
    -g
    -Wall
)

target_link_libraries(sem2d
  PRIVATE
    OpenMP::OpenMP_C
    $<$<TARGET_EXISTS:PkgConfig::FFTW3>:PkgConfig::FFTW3>
    $<$<TARGET_EXISTS:FFTW3::FFTW3>:FFTW3::FFTW3>
    m
)

set_target_properties(sem2d PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/bin"
)
