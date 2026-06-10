cmake_minimum_required(VERSION 3.16)
project(LegendreDirichletEqualAccuracyCpp LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
enable_testing()

include(cmake/QtensorCore.cmake)
add_qtensor_core("${CMAKE_CURRENT_LIST_DIR}")


function(add_qtensor_run_target target anchoring initial_condition output_dir qn_history_dir)
    set(options SAVE_M_EIGENVALUES)
    cmake_parse_arguments(ARG "${options}" "" "" ${ARGN})
    add_executable(${target} src/main_reference.cpp)
    target_link_libraries(${target} PRIVATE qtensor_core)
    if(ARG_SAVE_M_EIGENVALUES)
        set(save_m_eigenvalues 1)
    else()
        set(save_m_eigenvalues 0)
    endif()
    target_compile_definitions(${target} PRIVATE
        QTENSOR_DEFAULT_ANCHORING="${anchoring}"
        QTENSOR_DEFAULT_INITIAL_CONDITION="${initial_condition}"
        QTENSOR_DEFAULT_OUTPUT_DIR="${output_dir}"
        QTENSOR_DEFAULT_QN_HISTORY_DIR="${qn_history_dir}"
        QTENSOR_DEFAULT_SAVE_M_EIGENVALUES=${save_m_eigenvalues}
    )
endfunction()

# Defect-seeded one-click/IDE targets.
add_qtensor_run_target(qtensor_defect_wors_diagonal
    parallel
    wors_diagonal_defect
    cpp_eigen/output_defect_wors_diagonal
    cpp_eigen/output_defect_wors_diagonal/qn_steps)
add_qtensor_run_target(qtensor_defect_radial_hedgehog
    radial_defect
    radial_hedgehog_defect
    cpp_eigen/output_defect_radial_hedgehog
    cpp_eigen/output_defect_radial_hedgehog/qn_steps)
add_qtensor_run_target(qtensor_defect_double_half
    radial_defect
    double_half_defect
    cpp_eigen/output_defect_double_half
    cpp_eigen/output_defect_double_half/qn_steps
    SAVE_M_EIGENVALUES)
add_qtensor_run_target(qtensor_defect_wors_diagonal_vertical
    vertical
    wors_diagonal_defect
    cpp_eigen/output_defect_wors_diagonal_vertical
    cpp_eigen/output_defect_wors_diagonal_vertical/qn_steps
    SAVE_M_EIGENVALUES)
add_qtensor_run_target(qtensor_defect_wors_diagonal_vertical_matched
    vertical
    wors_diagonal_vertical_defect
    cpp_eigen/output_defect_wors_diagonal_vertical_matched
    cpp_eigen/output_defect_wors_diagonal_vertical_matched/qn_steps
    SAVE_M_EIGENVALUES)

add_executable(qtensor_self_tests tests/self_tests.cpp)
target_link_libraries(qtensor_self_tests PRIVATE qtensor_core)
add_test(NAME qtensor_self_tests COMMAND qtensor_self_tests)
add_test(NAME qtensor_invalid_reference_n
    COMMAND ${CMAKE_COMMAND} -E env
        REFERENCE_N=2abc
        FINAL_TIME=0.001
        REFERENCE_NT=1
        REFERENCE_SAVE_QN_HISTORY=0
        REFERENCE_OUTPUT_DIR=${CMAKE_BINARY_DIR}/invalid_env_output
        $<TARGET_FILE:qtensor_defect_double_half>)
set_tests_properties(qtensor_invalid_reference_n PROPERTIES WILL_FAIL TRUE)
