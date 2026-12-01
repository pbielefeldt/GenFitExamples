cmake_minimum_required(VERSION 3.10)
project(GFCylindricalExample LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find ROOT (Graf/Gpad/Graf3d are needed for the visualization in
# plot_tracks.h, Geom for the vacuum TGeo world used by GenFit's material
# interface)
find_package(ROOT REQUIRED COMPONENTS Core RIO Hist Graf Gpad Graf3d Geom MathCore Physics)

# Use environment variables for GenFit2.
# Inside the docker.io/pbielefeldt/genfit:02-03-00-2 container image these are
# already set to GENFIT=/opt/genfit/lib and GENFIT_INCDIR=/opt/genfit/include.
# Otherwise export something like
#   export GENFIT=.../genfit/lib/
#   export GENFIT_INCDIR=${GENFIT}/../include/
#   export LD_LIBRARY_PATH=${GENFIT}:${LD_LIBRARY_PATH}
find_path(GENFIT2_INCLUDE_DIR
    NAMES AbsTrackRep.h
    PATHS $ENV{GENFIT_INCDIR}
    DOC "GenFit2 include directory"
)

find_library(GENFIT2_LIBRARY
    NAMES genfit2
    PATHS $ENV{GENFIT}
    DOC "GenFit2 library"
)
if(NOT GENFIT2_INCLUDE_DIR OR NOT GENFIT2_LIBRARY)
    message(FATAL_ERROR "Could not find GenFit2. Please ensure GENFIT and GENFIT_INCDIR are set in your environment.")
endif()

message(STATUS "GenFit include dir: ${GENFIT2_INCLUDE_DIR}")
message(STATUS "GenFit library: ${GENFIT2_LIBRARY}")

add_executable(GFCylindricalExample GFCylindricalExample.cpp)
target_compile_options(GFCylindricalExample PRIVATE -Wall -Wextra)
target_include_directories(GFCylindricalExample PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${GENFIT2_INCLUDE_DIR}
)
target_link_libraries(GFCylindricalExample PRIVATE
    ${GENFIT2_LIBRARY}
    ROOT::Core ROOT::RIO ROOT::Hist ROOT::Graf ROOT::Gpad ROOT::Graf3d
    ROOT::Geom ROOT::MathCore ROOT::Physics
)
