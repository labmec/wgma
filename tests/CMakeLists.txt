# wgma regression tests
# they run the executables (modal_2d, meta_surf_2d) and check their outputs
# against analytical values (see reference_values.py)

find_package(Catch2 3 QUIET)
if(NOT TARGET Catch2::Catch2WithMain)
  include(FetchContent)
  if(NOT Catch2_SOURCE_DIR)
    message(STATUS "Downloading Catch2")
  endif()
  FetchContent_Declare(
    Catch2
    GIT_REPOSITORY https://github.com/catchorg/Catch2.git
    GIT_TAG        v3.3.2)
  FetchContent_MakeAvailable(Catch2)
endif()

# input files (copied to the build dir, where the tests run)
set(test_files
  calibrate.py
  reference_values.py
  data/modal_2d_rect_wg.json
  data/modal_2d_stepfiber.json
  data/meta_surf_2d_slab.json
  meshes/rect_wg.msh
  meshes/slab_metasurface.msh)
foreach(file ${test_files})
  configure_file(${file} ${file} COPYONLY)
endforeach()
# the step-index fiber mesh is shared with the examples
foreach(file stepfiber.msh stepfiber_arcdata.csv)
  configure_file(${PROJECT_SOURCE_DIR}/examples/meshes/${file}
    meshes/${file} COPYONLY)
endforeach()

# add_wgma_test(test_name target_of_executable_under_test DEFINE_NAME)
function(add_wgma_test name exe_target exe_define)
  add_executable(${name} ${name}.cpp test_utils.hpp)
  target_link_libraries(${name} PRIVATE
    Catch2::Catch2WithMain nlohmann_json::nlohmann_json)
  target_compile_definitions(${name} PRIVATE
    ${exe_define}="$<TARGET_FILE:${exe_target}>")
  # the executable under test must be built before running the test
  add_dependencies(${name} ${exe_target})
  add_test(NAME ${name} COMMAND ${name}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endfunction()

add_wgma_test(test_modal_2d modal_2d MODAL_2D_EXE)
add_wgma_test(test_meta_surf_2d meta_surf_2d META_SURF_2D_EXE)
