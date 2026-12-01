cmake_minimum_required(VERSION 3.10)
project(GFResidualExample LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find ROOT (Core/Hist for the histograms, Graf/Gpad for the canvases, Geom
# for the vacuum TGeo world used by GenFit's material interface)
find_package(ROOT REQUIRED COMPONENTS Core RIO Hist Graf Gpad Graf3d Geom MathCore Physics)

# GenFit2 via the shared module (GENFIT / GENFIT_INCDIR env vars; already set
# inside the docker.io/pbielefeldt/genfit:* container images).
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/../cmake)
find_package(GenFit REQUIRED)

add_executable(GFResidualExample minimal_genfit_residual_example.cpp)
target_compile_options(GFResidualExample PRIVATE -Wall -Wextra)
target_link_libraries(GFResidualExample PRIVATE
    genfit::genfit2
    ROOT::Core ROOT::RIO ROOT::Hist ROOT::Graf ROOT::Gpad ROOT::Graf3d
    ROOT::Geom ROOT::MathCore ROOT::Physics
)

add_test(NAME GFResidualExample COMMAND GFResidualExample)
set_tests_properties(GFResidualExample PROPERTIES TIMEOUT 300)
