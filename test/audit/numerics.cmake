add_executable(audit_cartmesh_metrics cartmesh_metrics.f90)
target_link_libraries(audit_cartmesh_metrics PRIVATE meshobj_cart const gemini3d)
intel_fortran_main_linker(audit_cartmesh_metrics)
add_test(NAME audit:cartmesh_metrics COMMAND audit_cartmesh_metrics)
set_tests_properties(audit:cartmesh_metrics PROPERTIES LABELS "unit;audit;numerics")

add_executable(audit_gravcurrents gravcurrents.f90)
target_link_libraries(audit_gravcurrents PRIVATE gemini3d_mpi gemini3d MUMPS::MUMPS)
intel_fortran_main_linker(audit_gravcurrents)
add_test(NAME audit:gravcurrents COMMAND audit_gravcurrents)
set_tests_properties(audit:gravcurrents PROPERTIES LABELS "unit;audit;numerics")

add_executable(audit_parallel_current parallel_current.f90)
target_link_libraries(audit_parallel_current PRIVATE gemini3d_mpi gemini3d MUMPS::MUMPS MPI::MPI_Fortran)
intel_fortran_main_linker(audit_parallel_current)
foreach(ranks IN ITEMS 1 2)
  test_mpi_command(${ranks} "" parallel_current_mpi_cmd)
  add_test(NAME audit:parallel_current_${ranks} COMMAND ${parallel_current_mpi_cmd} $<TARGET_FILE:audit_parallel_current>)
  test_mpi_props(audit:parallel_current_${ranks} ${ranks})
  set_tests_properties(audit:parallel_current_${ranks} PROPERTIES TIMEOUT 30 LABELS "unit;audit;numerics;mpi")
endforeach()

add_executable(audit_background_efield background_efield.f90)
target_link_libraries(audit_background_efield PRIVATE potential_nompi gemini3d_mpi gemini3d MUMPS::MUMPS)
intel_fortran_main_linker(audit_background_efield)
add_test(NAME audit:background_efield COMMAND audit_background_efield)
set_tests_properties(audit:background_efield PROPERTIES LABELS "unit;audit;numerics")

add_executable(audit_driver_longitude driver_longitude.f90)
target_link_libraries(audit_driver_longitude PRIVATE gemini3d)
intel_fortran_main_linker(audit_driver_longitude)
add_test(NAME audit:driver_longitude COMMAND audit_driver_longitude)
set_tests_properties(audit:driver_longitude PROPERTIES LABELS "unit;audit;physics")
if(Python_Interpreter_FOUND)
  foreach(driver IN ITEMS field precip)
    add_test(NAME audit:driver_coverage_${driver}
      COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_driver_coverage_failure.py
        $<TARGET_FILE:audit_driver_longitude> ${driver}-gap)
    set_tests_properties(audit:driver_coverage_${driver} PROPERTIES TIMEOUT 20 LABELS "unit;audit;physics")
  endforeach()
endif()
if(gemini3d_msis2)
  add_executable(audit_msis21_no msis21_no.f90)
  target_link_libraries(audit_msis21_no PRIVATE neutral_background gemini3d)
  intel_fortran_main_linker(audit_msis21_no)
  add_test(NAME audit:msis21_no COMMAND audit_msis21_no)
  set_tests_properties(audit:msis21_no PROPERTIES
    LABELS "unit;audit;physics;neutral"
    WORKING_DIRECTORY "${PROJECT_BINARY_DIR}")
endif()

add_executable(audit_fieldresolved_boundary fieldresolved_boundary.f90)
target_link_libraries(audit_fieldresolved_boundary PRIVATE gemini3d_mpi gemini3d MUMPS::MUMPS)
intel_fortran_main_linker(audit_fieldresolved_boundary)
add_test(NAME audit:fieldresolved_boundary COMMAND audit_fieldresolved_boundary)
set_tests_properties(audit:fieldresolved_boundary PROPERTIES LABELS "unit;audit;numerics")
if(Python_Interpreter_FOUND)
  add_test(NAME audit:fieldresolved_unsupported_boundary
    COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_fieldresolved_boundary_failure.py
      $<TARGET_FILE:audit_fieldresolved_boundary>)
  set_tests_properties(audit:fieldresolved_unsupported_boundary PROPERTIES TIMEOUT 30 LABELS "unit;audit;numerics")
endif()

add_executable(audit_fieldresolved_mpi_guard fieldresolved_mpi_guard.f90)
target_link_libraries(audit_fieldresolved_mpi_guard PRIVATE gemini3d_mpi gemini3d MUMPS::MUMPS MPI::MPI_Fortran)
intel_fortran_main_linker(audit_fieldresolved_mpi_guard)
test_mpi_command(2 "" fieldresolved_mpi_cmd)
add_test(NAME audit:fieldresolved_mpi_supported
  COMMAND ${fieldresolved_mpi_cmd} $<TARGET_FILE:audit_fieldresolved_mpi_guard> supported)
test_mpi_props(audit:fieldresolved_mpi_supported 2)
set_tests_properties(audit:fieldresolved_mpi_supported PROPERTIES TIMEOUT 30 LABELS "unit;audit;numerics;mpi")
if(Python_Interpreter_FOUND)
  add_test(NAME audit:fieldresolved_mpi_unsupported
    COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_mpi_fieldresolved_guard.py
      ${fieldresolved_mpi_cmd} $<TARGET_FILE:audit_fieldresolved_mpi_guard> unsupported)
  test_mpi_props(audit:fieldresolved_mpi_unsupported 2)
  set_tests_properties(audit:fieldresolved_mpi_unsupported PROPERTIES TIMEOUT 30 LABELS "unit;audit;numerics;mpi")
endif()

add_executable(audit_polarization_constant polarization_constant.f90)
target_link_libraries(audit_polarization_constant PRIVATE PDEelliptic const gemini3d MPI::MPI_Fortran MUMPS::MUMPS)
intel_fortran_main_linker(audit_polarization_constant)
foreach(boundary IN ITEMS periodic nonperiodic)
  add_test(NAME audit:polarization_constant_${boundary} COMMAND audit_polarization_constant ${boundary})
  set_tests_properties(audit:polarization_constant_${boundary} PROPERTIES LABELS "unit;audit;numerics")
endforeach()

add_executable(audit_polarization_anisotropy polarization_anisotropy.f90)
target_link_libraries(audit_polarization_anisotropy PRIVATE PDEelliptic const gemini3d MPI::MPI_Fortran MUMPS::MUMPS)
intel_fortran_main_linker(audit_polarization_anisotropy)
add_test(NAME audit:polarization_anisotropy COMMAND audit_polarization_anisotropy)
set_tests_properties(audit:polarization_anisotropy PROPERTIES LABELS "unit;audit;numerics")

add_executable(audit_halo_end halo_end.f90)
target_link_libraries(audit_halo_end PRIVATE mpimod const gemini3d MPI::MPI_Fortran)
intel_fortran_main_linker(audit_halo_end)

# magcalc keeps these procedures internal to its main program. Extract them
# without edits so the regression exercises production code, not a test copy.
set(_magcalc_source ${PROJECT_SOURCE_DIR}/src/utils/magcalc.f90)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${_magcalc_source})
file(READ ${_magcalc_source} _magcalc)
string(REGEX MATCH "  subroutine fixJ\\(J1,J2,J3\\).*end function integrate2D" MAGCALC_KERNELS "${_magcalc}")
string(REGEX MATCH "      Rcubed\\(:,:,:\\)=Rx\\*\\*2\\+Ry\\*\\*2.*Bphi\\(ipoints\\) = integrate2D\\(integrand,integrandend\\)"
  MAGCALC_2D "${_magcalc}")
if(NOT MAGCALC_KERNELS OR NOT MAGCALC_2D)
  message(FATAL_ERROR "Could not extract production magcalc kernels for audit regression")
endif()
configure_file(magcalc_kernels.f90.in magcalc_kernels.f90 @ONLY)
add_executable(audit_magcalc_kernels ${CMAKE_CURRENT_BINARY_DIR}/magcalc_kernels.f90)
target_link_libraries(audit_magcalc_kernels PRIVATE mpimod meshobj_cart const gemini3d MPI::MPI_Fortran)
intel_fortran_main_linker(audit_magcalc_kernels)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  target_compile_options(audit_magcalc_kernels PRIVATE -ffpe-trap=invalid,zero,overflow)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "^Intel" AND NOT WIN32)
  target_compile_options(audit_magcalc_kernels PRIVATE -fpe0)
endif()
foreach(ranks IN ITEMS 1 2 4)
  set(audit_mpi_flags ${MPIEXEC_PREFLAGS})
  if(ranks GREATER 2 AND MPI_C_LIBRARY_VERSION_STRING MATCHES "Open[ ]?MPI")
    list(APPEND audit_mpi_flags --map-by :OVERSUBSCRIBE)
  endif()
  foreach(probe IN ITEMS halo_end magcalc_kernels)
    add_test(NAME audit:${probe}_${ranks}
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} ${audit_mpi_flags}
        $<TARGET_FILE:audit_${probe}> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(audit:${probe}_${ranks} PROPERTIES
      TIMEOUT 60 PROCESSORS ${ranks} LABELS "unit;audit;numerics;mpi")
    if(ranks GREATER 2)
      set_property(TEST audit:${probe}_${ranks} APPEND PROPERTY ENVIRONMENT
        "OMPI_MCA_rmaps_base_oversubscribe=1"
        "PRTE_MCA_rmaps_base_oversubscribe=1")
    endif()
  endforeach()
endforeach()

add_executable(audit_diffusion_singular diffusion_singular.f90)
target_link_libraries(audit_diffusion_singular PRIVATE PDEparabolic const MPI::MPI_Fortran)
if(Python_Interpreter_FOUND)
  foreach(stage IN ITEMS euler tr bdf2)
    add_test(NAME audit:diffusion_singular_${stage}
      COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/check_diffusion_failure.py
        $<TARGET_FILE:audit_diffusion_singular> ${stage})
    set_tests_properties(audit:diffusion_singular_${stage} PROPERTIES TIMEOUT 30 LABELS "unit;audit;numerics")
  endforeach()
endif()
