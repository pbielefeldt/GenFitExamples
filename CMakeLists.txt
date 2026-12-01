cmake_minimum_required(VERSION 3.10)
project(GenFitExamples LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake)

enable_testing()

add_subdirectory(GFResidualExample)
add_subdirectory(GFDetPlaneExample)
add_subdirectory(GFCylindricalExample)
