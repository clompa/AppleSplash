# Bullet is isolated behind apple_bullet. Always use its double-precision ABI;
# mixing float headers with float64 libraries corrupts rigid-body state.
set(BULLET_SOURCE_ROOT "" CACHE PATH "Optional Bullet 3.24 source checkout")
add_library(apple_bullet INTERFACE)
if(BULLET_SOURCE_ROOT)
  set(USE_DOUBLE_PRECISION ON CACHE BOOL "" FORCE)
  set(BUILD_BULLET2_DEMOS OFF CACHE BOOL "" FORCE)
  set(BUILD_CPU_DEMOS OFF CACHE BOOL "" FORCE)
  set(BUILD_OPENGL3_DEMOS OFF CACHE BOOL "" FORCE)
  set(BUILD_BULLET3 OFF CACHE BOOL "" FORCE)
  set(BUILD_EXTRAS OFF CACHE BOOL "" FORCE)
  set(BUILD_UNIT_TESTS OFF CACHE BOOL "" FORCE)
  add_subdirectory("${BULLET_SOURCE_ROOT}" "${CMAKE_BINARY_DIR}/bullet" EXCLUDE_FROM_ALL)
  set(APPLE_BULLET_INCLUDE "${BULLET_SOURCE_ROOT}/src")
  target_link_libraries(apple_bullet INTERFACE BulletDynamics BulletCollision LinearMath)
else()
  # Debian installs double-precision libraries alongside the default float build.
  find_path(APPLE_BULLET_INCLUDE btBulletDynamicsCommon.h PATH_SUFFIXES bullet REQUIRED)
  foreach(component BulletDynamics BulletCollision LinearMath)
    find_library(APPLE_${component}_LIBRARY NAMES ${component}-float64 REQUIRED)
    target_link_libraries(apple_bullet INTERFACE "${APPLE_${component}_LIBRARY}")
  endforeach()
endif()

# The implementation is reviewed against this version. Record it in every run,
# and fail clearly instead of silently accepting a different numerical backend.
file(STRINGS "${APPLE_BULLET_INCLUDE}/LinearMath/btScalar.h" version_line
  REGEX "^#define BT_BULLET_VERSION [0-9]+")
if(NOT version_line MATCHES "BT_BULLET_VERSION 324$")
  message(FATAL_ERROR "AppleSplash requires Bullet 3.24 in double precision")
endif()
target_include_directories(apple_bullet SYSTEM INTERFACE "${APPLE_BULLET_INCLUDE}")
target_compile_definitions(apple_bullet INTERFACE BT_USE_DOUBLE_PRECISION)
message(STATUS "Rigid backend: Bullet 3.24, double precision (planar 2D and spatial 3D adapters)")
