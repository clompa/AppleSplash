cmake_minimum_required(VERSION 3.18)
project(AppleSplash VERSION 0.1.0 LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
option(APPLE_BUILD_VIEWER "Build the optional Polyscope application" OFF)
option(APPLE_ENABLE_OPENMP "Parallelize independent SPH particle loops" OFF)
set(EIGEN_ROOT "" CACHE PATH "Eigen source root (containing Eigen/Core)")
set(POLYSCOPE_ROOT "" CACHE PATH "Optional existing Polyscope source checkout with submodules")
if(EIGEN_ROOT)
  if(NOT EXISTS "${EIGEN_ROOT}/Eigen/Core")
    message(FATAL_ERROR "EIGEN_ROOT must contain Eigen/Core")
  endif()
  add_library(apple_eigen INTERFACE)
  target_include_directories(apple_eigen SYSTEM INTERFACE "${EIGEN_ROOT}")
else()
  find_package(Eigen3 3.3 REQUIRED NO_MODULE)
  add_library(apple_eigen INTERFACE)
  target_link_libraries(apple_eigen INTERFACE Eigen3::Eigen)
endif()
# A pinned single header avoids building another dependency. Set this path for offline builds.
set(JSON_INCLUDE_DIR "${CMAKE_BINARY_DIR}/deps/json" CACHE PATH "Directory containing nlohmann/json.hpp")
if(NOT EXISTS "${JSON_INCLUDE_DIR}/nlohmann/json.hpp")
  file(MAKE_DIRECTORY "${JSON_INCLUDE_DIR}/nlohmann")
  file(DOWNLOAD "https://raw.githubusercontent.com/nlohmann/json/v3.11.3/single_include/nlohmann/json.hpp"
    "${JSON_INCLUDE_DIR}/nlohmann/json.hpp"
    EXPECTED_HASH SHA256=9bea4c8066ef4a1c206b2be5a36302f8926f7fdc6087af5d20b417d0cf103ea6
    TLS_VERIFY ON)
endif()
include(cmake/Bullet.cmake)
add_library(apple_sim
  src/mesh_asset.cpp
  src/mesh_geometry.cpp
  src/config.cpp
  src/pressure_reactions.cpp
  src/rigid_mass.cpp
  src/rigid_frame_3d.cpp
  src/bullet_rigid_world.cpp
  src/bullet_rigid_world_3d.cpp
  src/rigid_geometry.cpp
  src/scene_initialization.cpp
  src/neighbors.cpp
  src/water_state.cpp
  src/simulation.cpp
  src/particle_removal.cpp
  src/output.cpp
  src/boundaries.cpp
  src/boundary_sampling.cpp
  src/boundary_volume.cpp
  src/sph_operators.cpp
  src/timestep.cpp
  src/dfsph.cpp
)
target_include_directories(apple_sim PUBLIC src)
target_include_directories(apple_sim SYSTEM PUBLIC "${JSON_INCLUDE_DIR}")
find_package(OpenSSL REQUIRED COMPONENTS Crypto)
target_link_libraries(apple_sim PUBLIC apple_eigen PRIVATE apple_bullet OpenSSL::Crypto)
if(APPLE_ENABLE_OPENMP)
  find_package(OpenMP REQUIRED COMPONENTS CXX)
  target_link_libraries(apple_sim PUBLIC OpenMP::OpenMP_CXX)
endif()
target_compile_options(apple_sim PRIVATE -Wall -Wextra -Wpedantic)
execute_process(COMMAND git rev-parse HEAD WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
  OUTPUT_VARIABLE APPLE_REV OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
if(NOT APPLE_REV)
  set(APPLE_REV "uncommitted")
endif()
target_compile_definitions(apple_sim PRIVATE APPLE_REV="${APPLE_REV}" APPLE_COMPILER="${CMAKE_CXX_COMPILER_ID}-${CMAKE_CXX_COMPILER_VERSION}" APPLE_BUILD_TYPE="${CMAKE_BUILD_TYPE}")
add_executable(dam_break apps/run.cpp)
target_link_libraries(dam_break PRIVATE apple_sim)
add_executable(boundary_profile apps/boundary_profile.cpp)
target_link_libraries(boundary_profile PRIVATE apple_sim)
include(CTest)
if(BUILD_TESTING)
  add_executable(water_state_tests tests/water_state.cpp)
  target_link_libraries(water_state_tests PRIVATE apple_sim)
  target_compile_definitions(water_state_tests PRIVATE APPLE_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
  add_test(NAME water_state COMMAND water_state_tests)
  add_executable(recorder_cadence_tests tests/recorder_cadence.cpp)
  target_link_libraries(recorder_cadence_tests PRIVATE apple_sim)
  add_test(NAME recorder_cadence COMMAND recorder_cadence_tests)
  add_executable(particle_removal_tests tests/particle_removal.cpp)
  target_link_libraries(particle_removal_tests PRIVATE apple_sim)
  add_test(NAME particle_removal COMMAND particle_removal_tests)
  add_executable(rigid_3d_tests tests/rigid_3d.cpp)
  target_link_libraries(rigid_3d_tests PRIVATE apple_sim)
  add_test(NAME rigid_3d COMMAND rigid_3d_tests)
  add_executable(mesh_asset_tests tests/mesh_asset.cpp)
  target_link_libraries(mesh_asset_tests PRIVATE apple_sim OpenSSL::Crypto)
  add_test(NAME mesh_asset COMMAND mesh_asset_tests)
  add_executable(boundary_velocity_refresh_tests tests/boundary_velocity_refresh.cpp)
  target_link_libraries(boundary_velocity_refresh_tests PRIVATE apple_sim)
  add_test(NAME boundary_velocity_refresh COMMAND boundary_velocity_refresh_tests)
  add_executable(parallel_tests tests/parallel.cpp)
  target_link_libraries(parallel_tests PRIVATE apple_sim)
  add_test(NAME parallel COMMAND parallel_tests)
  add_executable(rigid_contact_tests tests/rigid_contact.cpp)
  target_link_libraries(rigid_contact_tests PRIVATE apple_sim)
  add_test(NAME rigid_contact COMMAND rigid_contact_tests)
  add_executable(rigid_dynamics_tests tests/rigid_dynamics.cpp)
  target_link_libraries(rigid_dynamics_tests PRIVATE apple_sim)
  add_test(NAME rigid_dynamics COMMAND rigid_dynamics_tests)
  add_executable(pressure_reaction_tests tests/pressure_reactions.cpp)
  target_link_libraries(pressure_reaction_tests PRIVATE apple_sim)
  add_test(NAME pressure_reactions COMMAND pressure_reaction_tests)
  add_executable(kinematic_tests tests/kinematic.cpp)
  target_link_libraries(kinematic_tests PRIVATE apple_sim)
  add_test(NAME kinematic COMMAND kinematic_tests)
  add_executable(fixed_circle_tests tests/fixed_circle.cpp)
  target_link_libraries(fixed_circle_tests PRIVATE apple_sim)
  add_test(NAME fixed_circle COMMAND fixed_circle_tests)
  add_executable(divergence_switch_tests tests/divergence_switch.cpp)
  target_link_libraries(divergence_switch_tests PRIVATE apple_sim)
  add_test(NAME divergence_switch COMMAND divergence_switch_tests)
  add_executable(boundary_volume_tests tests/boundary_volume.cpp)
  target_link_libraries(boundary_volume_tests PRIVATE apple_sim)
  add_test(NAME boundary_volume COMMAND boundary_volume_tests)
  add_executable(boundary_sampling_tests tests/boundary_sampling.cpp)
  target_link_libraries(boundary_sampling_tests PRIVATE apple_sim)
  add_test(NAME boundary_sampling COMMAND boundary_sampling_tests)
  add_executable(physics_tests tests/physics.cpp)
  target_link_libraries(physics_tests PRIVATE apple_sim)
  add_test(NAME physics COMMAND physics_tests)
  add_executable(dfsph_tests tests/dfsph.cpp)
  target_link_libraries(dfsph_tests PRIVATE apple_sim)
  add_test(NAME dfsph COMMAND dfsph_tests)
  add_executable(operator_audit tests/operator_audit.cpp)
  target_link_libraries(operator_audit PRIVATE apple_sim)
  add_test(NAME operator_audit COMMAND operator_audit)
  add_executable(xsph_tests tests/xsph.cpp)
  target_link_libraries(xsph_tests PRIVATE apple_sim)
  add_test(NAME xsph COMMAND xsph_tests)
  add_executable(three_d_tests tests/three_d.cpp)
  target_link_libraries(three_d_tests PRIVATE apple_sim)
  add_test(NAME three_d COMMAND three_d_tests)
  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(Python3_Interpreter_FOUND)
    add_test(NAME water_state_workflow COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/water_state_workflow.py" "$<TARGET_FILE:dam_break>")
    add_test(NAME experiment_workflow COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/experiment_workflow.py" "$<TARGET_FILE:dam_break>")
    add_test(NAME managed_experiment COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/managed_experiment.py" "$<TARGET_FILE:dam_break>")
    add_test(NAME runtime_assets COMMAND "${Python3_EXECUTABLE}"
      "${CMAKE_SOURCE_DIR}/tests/runtime_assets.py" "$<TARGET_FILE:dam_break>")
  endif()
endif()
if(APPLE_BUILD_VIEWER)
  if(POLYSCOPE_ROOT)
    add_subdirectory("${POLYSCOPE_ROOT}" "${CMAKE_BINARY_DIR}/polyscope" EXCLUDE_FROM_ALL)
  else()
    include(FetchContent)
    FetchContent_Declare(polyscope GIT_REPOSITORY https://github.com/nmwsharp/polyscope.git
      GIT_TAG v2.6.1 GIT_SHALLOW TRUE)
    FetchContent_MakeAvailable(polyscope)
  endif()
  add_executable(dam_viewer apps/viewer.cpp apps/mesh_display.cpp)
  target_link_libraries(dam_viewer PRIVATE apple_sim polyscope)
endif()
