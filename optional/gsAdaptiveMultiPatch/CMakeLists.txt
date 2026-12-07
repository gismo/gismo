# Opt-in adaptive multipatch redistribution module for G+Smo.
project(gsAdaptiveMultiPatch LANGUAGES CXX)

include(gsConfig)
add_library(${PROJECT_NAME} OBJECT
  gsAdaptiveMultiPatchBuilder.cpp
  gsAdaptiveMultiPatchBuilder.h)
set_target_properties(${PROJECT_NAME} PROPERTIES
  COMPILE_DEFINITIONS gismo_EXPORTS
  POSITION_INDEPENDENT_CODE ON
  CXX_VISIBILITY_PRESET hidden
  VISIBILITY_INLINES_HIDDEN ON
  FOLDER "G+Smo extensions")
set(gismo_EXTENSIONS ${gismo_EXTENSIONS} $<TARGET_OBJECTS:${PROJECT_NAME}>
  CACHE INTERNAL "Gismo extensions to be included")

install(FILES gsAdaptiveMultiPatchBuilder.h DESTINATION include/gismo/gsAdaptiveMultiPatch)
install(DIRECTORY filedata/ DESTINATION share/gismodata)

if(GISMO_BUILD_EXAMPLES)
  set(EXECUTABLE_OUTPUT_PATH "${CMAKE_BINARY_DIR}/bin")
  foreach(example rh_poisson_example rh_refinement_example)
    add_gismo_executable("${CMAKE_CURRENT_SOURCE_DIR}/examples/${example}.cpp")
    set_target_properties(${example} PROPERTIES FOLDER "G+Smo extensions/${PROJECT_NAME}")
    set_tests_properties(${example} PROPERTIES LABELS "examples;${PROJECT_NAME}")
    install(TARGETS ${example} DESTINATION "${BIN_INSTALL_DIR}" COMPONENT exe OPTIONAL)
  endforeach()
endif()

if(GISMO_BUILD_UNITTESTS)
  set(gismo_UNITTESTS ${gismo_UNITTESTS}
    "${CMAKE_CURRENT_SOURCE_DIR}/unittests/gsAdaptiveMultiPatchBuilder_test.cpp"
    CACHE INTERNAL "gismo list of unittests")
  if(TARGET rh_refinement_example)
    set(sphere_test_dir "${CMAKE_CURRENT_BINARY_DIR}/sphere_test/build")
    file(MAKE_DIRECTORY "${sphere_test_dir}")
    add_test(NAME rh_refinement_sphere_surface
      COMMAND "${CMAKE_COMMAND}" "-DEXAMPLE=$<TARGET_FILE:rh_refinement_example>"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/unittests/check_sphere_surface.cmake")
    set_tests_properties(rh_refinement_sphere_surface PROPERTIES
      WORKING_DIRECTORY "${sphere_test_dir}"
      LABELS "examples;regression;${PROJECT_NAME}"
      TIMEOUT 900)
  endif()
endif()
