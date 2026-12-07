execute_process(
  COMMAND "${EXAMPLE}" -d pde/surfacepoisson_sphere_bvp.xml
    -a 0 -b 1958 -m 1 -i 2 --plot --exactGeo --no-open
  RESULT_VARIABLE result
  OUTPUT_VARIABLE output
  ERROR_VARIABLE output)
message("${output}")
if(NOT result STREQUAL "0")
  message(FATAL_ERROR "Sphere example failed with result: ${result}")
endif()

# Check the sampled position error of the projected composition against the
# direct composition. Parse the current run's output, not an appended report
# from a previous test.
string(REGEX MATCH "<Error> Position_Linf = ([^,\r\n]+)" position_line "${output}")
set(position_error "${CMAKE_MATCH_1}")
if(NOT position_line OR NOT position_error MATCHES "^[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?$")
  message(FATAL_ERROR "Missing or non-finite sphere position error: '${position_error}'")
endif()
# The unit-sphere fixture gives about 0.011 with this mesh and sweep count.
# Leave headroom for platform differences while checking geometric accuracy.
set(MAX_POSITION_ERROR 0.02)
if(position_error GREATER MAX_POSITION_ERROR)
  message(FATAL_ERROR
    "Sphere position error ${position_error} exceeds ${MAX_POSITION_ERROR}")
endif()
