cmake_minimum_required(VERSION 3.15)
project(amg_krylov_samples LANGUAGES Fortran CXX)

find_package(MPI REQUIRED COMPONENTS Fortran CXX)
find_package(psblas CONFIG REQUIRED HINTS "${PSBLAS_INSTALL_DIR}")
find_package(amg4psblas CONFIG REQUIRED HINTS "${AMG4PSBLAS_INSTALL_DIR}")

enable_testing()
set(CMAKE_Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/modules")
set(EXEDIR "${CMAKE_CURRENT_BINARY_DIR}/runs")
file(MAKE_DIRECTORY "${EXEDIR}")

add_library(lyapunov_input STATIC ../pdegen/data_input.f90)
target_include_directories(lyapunov_input PUBLIC "${CMAKE_Fortran_MODULE_DIRECTORY}")
target_link_libraries(lyapunov_input PRIVATE psblas::base MPI::MPI_Fortran)

foreach(kind IN ITEMS lyapunov lyapunov_block)
  foreach(d IN ITEMS 2 3)
    configure_file("runs/amg_${kind}${d}d.inp" "${EXEDIR}/amg_${kind}${d}d.inp" COPYONLY)
  endforeach()

  foreach(arith IN ITEMS s d c z)
    set(sample "amg_${arith}${kind}_sample")
    add_executable(${sample} "${sample}.F90")
    target_link_libraries(${sample} PRIVATE lyapunov_input amg4psblas::amgprec
      psblas::krylov psblas::util psblas::ext MPI::MPI_Fortran)
    if(TARGET psblas::cuda)
      target_compile_definitions(${sample} PRIVATE PSB_HAVE_CUDA)
      target_link_libraries(${sample} PRIVATE psblas::cuda)
    endif()
    set_target_properties(${sample} PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${EXEDIR}")
    foreach(d IN ITEMS 2 3)
      add_test(NAME "${sample}_${d}d"
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:${sample}> ${MPIEXEC_POSTFLAGS} "amg_${kind}${d}d.inp")
      set_tests_properties("${sample}_${d}d" PROPERTIES WORKING_DIRECTORY "${EXEDIR}")
    endforeach()
  endforeach()
endforeach()
