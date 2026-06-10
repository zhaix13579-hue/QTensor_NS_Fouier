cmake_minimum_required(VERSION 3.16)
project(QTensorEfficiencySmooth LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(QTENSOR_ROOT "${CMAKE_CURRENT_LIST_DIR}/../.." CACHE PATH "Path to CXX_LegendreDirichlet_Package")
include("${QTENSOR_ROOT}/cmake/QtensorCore.cmake")
add_qtensor_core("${QTENSOR_ROOT}")

add_executable(qtensor_efficiency_smooth main.cpp)
target_link_libraries(qtensor_efficiency_smooth PRIVATE qtensor_core)
