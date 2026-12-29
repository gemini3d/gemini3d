set_property(DIRECTORY PROPERTY LABELS ionization)

if(gemini3d_glow AND Python_Interpreter_FOUND)
  add_executable(test_glow_diagnostics glow_diagnostics.f90)
  target_link_libraries(test_glow_diagnostics PRIVATE glow_diagnostics)
  add_test(NAME glow:diagnostics
    COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_glow_diagnostics.py $<TARGET_FILE:test_glow_diagnostics>)
  set_tests_properties(glow:diagnostics PROPERTIES LABELS "gemini3d:unit;ionization" TIMEOUT 30)

  # The stub replaces the GLOW entry point when linking static libraries.
  if(NOT BUILD_SHARED_LIBS)
    add_executable(test_glow_wrapper glow_wrapper.f90)
    target_link_libraries(test_glow_wrapper PRIVATE gemini3d)
    if(CMAKE_Fortran_COMPILER_ID MATCHES "^Intel")
      set_property(TARGET test_glow_wrapper PROPERTY LINKER_LANGUAGE Fortran)
    endif()
    add_test(NAME glow:wrapper_diagnostics
      COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_glow_diagnostics.py
        $<TARGET_FILE:test_glow_wrapper> wrapper)
    set_tests_properties(glow:wrapper_diagnostics PROPERTIES LABELS "gemini3d:unit;ionization" TIMEOUT 30)
  endif()
endif()

add_executable(test_fang test_fang.f90)
target_link_libraries(test_fang PRIVATE fang fang_run assert const msis::msis)

add_test(NAME fangIonize COMMAND test_fang)
set_property(TEST fangIonize PROPERTY LABELS "gemini3d:unit")

if(H5PY_FOUND)
  add_test(NAME fangIonize:python
  COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_fang.py $<TARGET_FILE:test_fang>
  )
  set_property(TEST fangIonize:python PROPERTY LABELS "gemini3d:unit;gemini3d:python")
endif()
