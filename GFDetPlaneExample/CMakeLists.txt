cmake_minimum_required(VERSION 3.10)
project(GFDetPlaneExample LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find ROOT (Core/Hist for histograms, Geom for the vacuum TGeo world used by
# GenFit's material interface)
find_package(ROOT REQUIRED COMPONENTS Core RIO Hist Graf Gpad Graf3d Geom MathCore Physics)

# GenFit2 via the shared module (GENFIT / GENFIT_INCDIR env vars; already set
# inside the docker.io/pbielefeldt/genfit:* container images).
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/../cmake)
find_package(GenFit REQUIRED)

set(GF_LIBS
    genfit::genfit2
    ROOT::Core ROOT::RIO ROOT::Hist ROOT::Graf ROOT::Gpad ROOT::Graf3d
    ROOT::Geom ROOT::MathCore ROOT::Physics
)

# The example: DetPlane lab/plane semantics + end-to-end fit with the two
# read-out plane modes.
add_executable(GFDetPlaneExample detplane_uvw_xyz_test.cpp)
target_compile_options(GFDetPlaneExample PRIVATE -Wall -Wextra)
target_link_libraries(GFDetPlaneExample PRIVATE ${GF_LIBS})

# Candidate GenFit unit tests (pure DetPlane algebra round-trips) — built so
# they stay compilable, but not registered as a ctest: they test GenFit, not
# this example.
add_executable(GFDetPlaneUnitTests detplane_unit_tests.cpp)
target_compile_options(GFDetPlaneUnitTests PRIVATE -Wall -Wextra)
target_link_libraries(GFDetPlaneUnitTests PRIVATE ${GF_LIBS})

add_test(NAME GFDetPlaneExample COMMAND GFDetPlaneExample)
set_tests_properties(GFDetPlaneExample PROPERTIES TIMEOUT 300)
