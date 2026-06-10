cmake_minimum_required(VERSION 3.16)
project(BE_cpp_periodic_fft LANGUAGES CXX)

option(BE_USE_OPENMP "Use OpenMP for local closure/block loops" ON)
option(BE_USE_FFTW "Use FFTW3 for periodic spectral derivatives" ON)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

add_compile_options($<$<CONFIG:Release>:-O3> $<$<CONFIG:Release>:-march=native>)

if(BE_USE_OPENMP)
  find_package(OpenMP)
endif()

if(BE_USE_FFTW)
  find_package(PkgConfig QUIET)
  if(PkgConfig_FOUND)
    pkg_check_modules(FFTW3 QUIET IMPORTED_TARGET fftw3)
  endif()
  if(NOT FFTW3_FOUND)
    find_path(FFTW3_INCLUDE_DIR fftw3.h HINTS /opt/homebrew/include /usr/local/include /usr/include)
    find_library(FFTW3_LIBRARY NAMES fftw3 HINTS /opt/homebrew/lib /usr/local/lib /usr/lib)
    if(FFTW3_INCLUDE_DIR AND FFTW3_LIBRARY)
      set(FFTW3_FOUND TRUE)
      add_library(FFTW3::FFTW3 UNKNOWN IMPORTED)
      set_target_properties(FFTW3::FFTW3 PROPERTIES
        IMPORTED_LOCATION "${FFTW3_LIBRARY}"
        INTERFACE_INCLUDE_DIRECTORIES "${FFTW3_INCLUDE_DIR}")
    endif()
  endif()
endif()

set(COMMON_SRC
  src/common/small_linalg.cpp
  src/common/quasi_entropy.cpp
  src/common/bfgs_line_search.cpp
  src/common/closure.cpp
  src/common/derivatives.cpp
  src/common/gmres.cpp
  src/common/model_kernels.cpp
)

add_library(be_periodic_common ${COMMON_SRC})
target_include_directories(be_periodic_common PUBLIC src/common)

if(OpenMP_CXX_FOUND)
  target_link_libraries(be_periodic_common PUBLIC OpenMP::OpenMP_CXX)
  target_compile_definitions(be_periodic_common PUBLIC BE_HAVE_OPENMP=1)
endif()

if(FFTW3_FOUND)
  if(TARGET PkgConfig::FFTW3)
    target_link_libraries(be_periodic_common PUBLIC PkgConfig::FFTW3)
  else()
    target_link_libraries(be_periodic_common PUBLIC FFTW3::FFTW3)
  endif()
  target_compile_definitions(be_periodic_common PUBLIC BE_HAVE_FFTW=1)
  message(STATUS "Using FFTW3 for periodic spectral derivatives")
else()
  message(WARNING "FFTW3 not found; PeriodicSpectral2D will allow only n<=8 naive fallback")
endif()

add_executable(be_periodic_fft src/main_periodic_fft.cpp)
target_link_libraries(be_periodic_fft PRIVATE be_periodic_common)
