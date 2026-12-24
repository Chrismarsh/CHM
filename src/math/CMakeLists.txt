# The integrator and its MPI tests also build independently of the full CHM stack.
cmake_minimum_required(VERSION 3.30)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    project(CHMCvode LANGUAGES C CXX)
    option(BUILD_TESTS "Build the CVODE MPI tests" ON)
    if(BUILD_TESTS)
        enable_testing()
    endif()
    find_package(MPI REQUIRED COMPONENTS C CXX)
endif()

find_package(SUNDIALS 7.0 CONFIG REQUIRED COMPONENTS cvode nvecparallel sunlinsolspgmr)
add_library(chm_cvode STATIC cvode_integrator.cpp)
target_compile_features(chm_cvode PUBLIC cxx_std_20)
target_compile_definitions(chm_cvode PUBLIC CHM_USE_SUNDIALS)
target_include_directories(chm_cvode PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(chm_cvode PUBLIC MPI::MPI_CXX SUNDIALS::cvode
                                       SUNDIALS::nvecparallel SUNDIALS::sunlinsolspgmr)

if(BUILD_TESTS)
    add_executable(test_cvode ../tests/test_cvode.cpp)
    target_link_libraries(test_cvode PRIVATE chm_cvode)
    foreach(ranks RANGE 1 2)
        if(NOT MPIEXEC_MAX_NUMPROCS OR ranks LESS_EQUAL MPIEXEC_MAX_NUMPROCS)
            add_test(NAME cvode_mpi_${ranks}
                     COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${MPIEXEC_PREFLAGS}
                             $<TARGET_FILE:test_cvode> ${MPIEXEC_POSTFLAGS})
            set_tests_properties(cvode_mpi_${ranks} PROPERTIES PROCESSORS ${ranks})
        endif()
    endforeach()
endif()
