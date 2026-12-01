######################################################################
## CMakeLists.txt --- src/gsEigen
## This file is part of the G+Smo library.
##
## Configures the external Eigen 5 library. Added from the root
## CMakeLists.txt; the headers in this folder are collected, like those of
## every other module, by src/CMakeLists.txt.
##
## Sets in the cache:        EIGEN_INCLUDE_DIR (via FindEigen.cmake),
##                           GISMO_INCLUDE_DIRS (appended)
## Sets in the parent scope: GISMO_Eigen_FROM_MIRROR, Eigen_FOUND,
##                           Eigen_VERSION, Eigen_DIR (mirror only)
######################################################################

# Eigen 5 requires C++14. "98" needs its own test: it compares numerically greater than 14.
if("x${CMAKE_CXX_STANDARD}" STREQUAL "x98" OR CMAKE_CXX_STANDARD LESS 14)
  message(FATAL_ERROR "Eigen 5 requires C++14 or newer (CMAKE_CXX_STANDARD=${CMAKE_CXX_STANDARD})")
endif()

# GISMO_Eigen selects where Eigen 5 comes from (see cmake/gsOptions.cmake):
#   Find   - cmake/FindEigen.cmake: Eigen_DIR exclusively if set, else the usual CMake search
#   Mirror - clone GISMO_Eigen_MIRROR_URL (tag 5.0.0) into external/Eigen and use that
#   Auto   - Find; if that yields no Eigen 5.x, Mirror
# GISMO_Eigen_FROM_MIRROR records the outcome for gsInstall.cmake: only a mirror clone is installed with G+Smo.
string(TOUPPER "${GISMO_Eigen}" _gismo_eigen_mode)
if(NOT _gismo_eigen_mode MATCHES "^(FIND|MIRROR|AUTO)$")
  message(FATAL_ERROR "GISMO_Eigen='${GISMO_Eigen}' is not one of Find, Mirror, Auto.")
endif()
if(_gismo_eigen_mode STREQUAL "MIRROR" AND Eigen_DIR)
  message(WARNING "Eigen_DIR='${Eigen_DIR}' is ignored because GISMO_Eigen=Mirror. Configure with -DGISMO_Eigen=Find (or Auto) to use it, or with -UEigen_DIR to silence this warning.")
endif()
set(GISMO_Eigen_FROM_MIRROR OFF)

if(NOT _gismo_eigen_mode STREQUAL "MIRROR")
  # Auto searches QUIET: a miss there is not an error, and the fallback message below names what was rejected.
  if(_gismo_eigen_mode STREQUAL "AUTO")
    set(_gismo_eigen_quiet QUIET)
  else()
    set(_gismo_eigen_quiet "")
  endif()
  find_package(Eigen 5.0 ${_gismo_eigen_quiet})             # no REQUIRED: our own errors below name the remedies

  if(NOT Eigen_FOUND OR NOT Eigen_VERSION VERSION_LESS 6)
    # cmake/FindEigen.cmake sets Eigen_REJECTED_DIR (and unsets EIGEN_INCLUDE_DIR)
    # only when the find failed outright. A too-new Eigen (found, but rejected by
    # the VERSION_LESS 6 test above) leaves EIGEN_INCLUDE_DIR cached and
    # Eigen_REJECTED_DIR empty, so fall back to it for the message. With Eigen_DIR
    # searched exclusively (NO_DEFAULT_PATH), an empty/NOTFOUND rejected dir means
    # nothing was found in Eigen_DIR itself, which the message should name.
    set(_gismo_eigen_rejected_dir "${Eigen_REJECTED_DIR}")
    if(NOT _gismo_eigen_rejected_dir)
      set(_gismo_eigen_rejected_dir "${EIGEN_INCLUDE_DIR}")
    endif()
    set(_gismo_eigen_rejected_version "")
    if(Eigen_VERSION)
      set(_gismo_eigen_rejected_version " (version '${Eigen_VERSION}')")
    endif()
    if((NOT _gismo_eigen_rejected_dir OR _gismo_eigen_rejected_dir MATCHES "-NOTFOUND$") AND Eigen_DIR)
      set(_gismo_eigen_found_desc "no Eigen found in Eigen_DIR='${Eigen_DIR}'")
    else()
      set(_gismo_eigen_found_desc "found: '${_gismo_eigen_rejected_dir}'${_gismo_eigen_rejected_version}")
    endif()

    if(_gismo_eigen_mode STREQUAL "FIND")
      message(FATAL_ERROR "G+Smo requires Eigen 5.x (${_gismo_eigen_found_desc}). Either pass -DEigen_DIR=<Eigen 5 source tree or install prefix>, or configure with -DGISMO_Eigen=Mirror (or Auto) to clone Eigen 5.0.0 into external/Eigen.")
    endif()
    # An explicit Eigen_DIR that does not hold Eigen 5.x is likely a mistake: say so louder than a status line.
    if(Eigen_DIR)
      set(_gismo_eigen_msg_type WARNING)
    else()
      set(_gismo_eigen_msg_type STATUS)
    endif()
    message(${_gismo_eigen_msg_type} "GISMO_Eigen=Auto: no usable Eigen 5.x (${_gismo_eigen_found_desc}); falling back to the mirror ${GISMO_Eigen_MIRROR_URL}.")
    set(GISMO_Eigen_FROM_MIRROR ON)
  endif()
else()
  set(GISMO_Eigen_FROM_MIRROR ON)
endif()

if(GISMO_Eigen_FROM_MIRROR)
  # Without a usable clone, reset the fetch: its ExternalProject stamps in the build tree survive a deleted
  # clone (the re-download is then skipped), and that skipped fetch leaves an empty external/Eigen behind,
  # which gismo_fetch_directory() treats as present. A non-empty folder is never deleted here.
  if(NOT EXISTS "${PROJECT_SOURCE_DIR}/external/Eigen/signature_of_eigen3_matrix_library")
    file(REMOVE_RECURSE "${gismo_BINARY_DIR}/external/Eigen_fetch")
    file(GLOB _gismo_eigen_clone "${PROJECT_SOURCE_DIR}/external/Eigen/*")
    if(NOT _gismo_eigen_clone)
      file(REMOVE_RECURSE "${PROJECT_SOURCE_DIR}/external/Eigen")
    endif()
  endif()
  gismo_fetch_directory(Eigen
    GIT_REPOSITORY ${GISMO_Eigen_MIRROR_URL}
    GIT_TAG        5.0.0
    GIT_SHALLOW    TRUE
    DESTINATION    external)
  set(Eigen_DIR "${PROJECT_SOURCE_DIR}/external/Eigen")   # normal variable: shadows a user cache entry, leaves it intact
  # FindEigen.cmake restarts its search when Eigen_DIR changes: a find_package(Eigen) in an optional
  # module must see the same value, or it would drop the clone from the cache.
  set(Eigen_DIR "${Eigen_DIR}" PARENT_SCOPE)
  # FindEigen.cmake drops the cached EIGEN_INCLUDE_DIR whenever Eigen_DIR changes, so this call
  # searches the clone even when an earlier find_package(Eigen) in this configure cached another directory.
  find_package(Eigen 5.0)

  if(NOT Eigen_FOUND OR NOT Eigen_VERSION VERSION_LESS 6)
    message(FATAL_ERROR "G+Smo requires Eigen 5.x, but ${PROJECT_SOURCE_DIR}/external/Eigen (cloned from ${GISMO_Eigen_MIRROR_URL}, tag 5.0.0) does not contain a usable Eigen 5.x. gismo_fetch_directory() never re-fetches an existing directory, so if that clone is missing, partial, or the wrong version, delete ${PROJECT_SOURCE_DIR}/external/Eigen by hand and reconfigure.")
  endif()
endif()
message(STATUS "Eigen ${Eigen_VERSION}: ${EIGEN_INCLUDE_DIR}")

set(GISMO_INCLUDE_DIRS ${GISMO_INCLUDE_DIRS} ${EIGEN_INCLUDE_DIR}
  CACHE INTERNAL "${PROJECT_NAME} include directories" FORCE)

set(GISMO_Eigen_FROM_MIRROR ${GISMO_Eigen_FROM_MIRROR} PARENT_SCOPE)
set(Eigen_FOUND             ${Eigen_FOUND}             PARENT_SCOPE)
set(Eigen_VERSION           ${Eigen_VERSION}           PARENT_SCOPE)
