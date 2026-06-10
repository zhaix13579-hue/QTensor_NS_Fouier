cmake_minimum_required(VERSION 3.16)

project(be2_periodic_core LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(Eigen3 QUIET)
if(NOT Eigen3_FOUND)
    find_path(EIGEN3_INCLUDE_DIR
        NAMES Eigen/Dense
        PATHS /opt/homebrew/include/eigen3 /usr/local/include/eigen3 /usr/include/eigen3
        REQUIRED)
endif()

find_path(FFTW3_INCLUDE_DIR
    NAMES fftw3.h
    PATHS /opt/homebrew/include /usr/local/include /usr/include
    REQUIRED)

find_library(FFTW3_LIBRARY
    NAMES fftw3
    PATHS /opt/homebrew/lib /usr/local/lib /usr/lib
    REQUIRED)

file(GLOB BE2_CORE_SOURCES CONFIGURE_DEPENDS src/*.cpp)

add_library(be2_periodic_core STATIC ${BE2_CORE_SOURCES})
target_include_directories(be2_periodic_core
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
    PRIVATE
        ${FFTW3_INCLUDE_DIR})

if(Eigen3_FOUND)
    target_link_libraries(be2_periodic_core PUBLIC Eigen3::Eigen)
else()
    target_include_directories(be2_periodic_core PUBLIC ${EIGEN3_INCLUDE_DIR})
endif()

target_link_libraries(be2_periodic_core PUBLIC ${FFTW3_LIBRARY})

add_executable(be2_core_smoke examples/core_smoke.cpp)
target_link_libraries(be2_core_smoke PRIVATE be2_periodic_core)

enable_testing()
add_test(NAME be2_core_smoke COMMAND be2_core_smoke)
