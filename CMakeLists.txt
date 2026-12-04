cmake_minimum_required(VERSION 3.26)
project(KRANOS LANGUAGES CXX)

find_package(Geant4 REQUIRED ui_all vis_all)
include(${Geant4_USE_FILE})

file(GLOB sources CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cc")
file(GLOB macros "${CMAKE_CURRENT_SOURCE_DIR}/macros/*.mac")
file(GLOB condor_files "${CMAKE_CURRENT_SOURCE_DIR}/condor_submission/*")
file(COPY ${macros} ${condor_files} DESTINATION "${CMAKE_CURRENT_BINARY_DIR}")

add_executable(sim sim.cc ${sources})
target_compile_features(sim PRIVATE cxx_std_17)
target_include_directories(sim PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_compile_definitions(sim PRIVATE
    KRANOS_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
    KRANOS_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}")
target_link_libraries(sim PRIVATE ${Geant4_LIBRARIES} uuid)
add_custom_target(Tutorial DEPENDS sim)
