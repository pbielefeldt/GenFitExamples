cmake_minimum_required(VERSION 3.10)
project(GFCylindricalExample LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find ROOT (Graf/Gpad/Graf3d are needed for the visualization in
# plot_tracks.h, Geom for the vacuum TGeo world used by GenFit's material
# interface)
find_package(ROOT REQUIRED COMPONENTS Core RIO Hist Graf Gpad Graf3d Geom MathCore Physics)

# GenFit2 via the shared module (GENFIT / GENFIT_INCDIR env vars; already set
# inside the docker.io/pbielefeldt/genfit:* container images).
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/../cmake)
find_package(GenFit REQUIRED)

add_executable(GFCylindricalExample GFCylindricalExample.cpp)
target_compile_options(GFCylindricalExample PRIVATE -Wall -Wextra)
target_include_directories(GFCylindricalExample PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(GFCylindricalExample PRIVATE
    genfit::genfit2
    ROOT::Core ROOT::RIO ROOT::Hist ROOT::Graf ROOT::Gpad ROOT::Graf3d
    ROOT::Geom ROOT::MathCore ROOT::Physics
)

# Smoke tests via CTest: small event counts, with and without a magnetic
# field (both are command-line options, see GFCylindricalExample.cpp).
add_test(NAME GFCylindricalExample_B0    COMMAND GFCylindricalExample --events 100)
add_test(NAME GFCylindricalExample_B15kG COMMAND GFCylindricalExample --events 100 --bfield 15.0)
set_tests_properties(GFCylindricalExample_B0 GFCylindricalExample_B15kG PROPERTIES TIMEOUT 300)
