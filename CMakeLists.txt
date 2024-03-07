cmake_minimum_required(VERSION 3.15...3.25)


project(AM3 VERSION 1.0.1 LANGUAGES CXX)
include(GNUInstallDirs)

# RPATH setting so that the build libraries can load each other
if(APPLE)
    set(CMAKE_INSTALL_RPATH "@loader_path")
else()
    set(CMAKE_INSTALL_RPATH "$ORIGIN")
endif()
if(SKBUILD)
    set(CMAKE_INSTALL_LIBDIR ".")
endif()

find_package(GSL REQUIRED)
find_package(Eigen3 CONFIG REQUIRED)

option(PYTHON "Build python bindings" ON)
option(BUILD_SHARED_LIBS "Turn off to build and link AM3 as static library" ON)

add_library(am3)
target_include_directories(am3 PUBLIC include)
add_library(AM3::am3 ALIAS am3)
target_link_libraries(am3 PUBLIC Eigen3::Eigen GSL::gsl GSL::gslcblas)
add_subdirectory(src)
install(TARGETS am3 DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Runtime)

if (PYTHON)
    add_subdirectory(libpython)
endif()
