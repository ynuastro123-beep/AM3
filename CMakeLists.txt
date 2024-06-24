cmake_minimum_required(VERSION 3.15...3.25)


project(AM3 VERSION 1.0.1 LANGUAGES CXX)
set(AM3_VERSION ${PROJECT_VERSION})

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
find_library(MATH_LIBRARY m)
find_package(OpenMP REQUIRED)

option(PYTHON "Build python bindings" ON)
option(BUILD_SHARED_LIBS "Turn off to build and link AM3 as static library" ON)

add_library(am3)
add_library(AM3::am3 ALIAS am3) # namespaced alias
target_compile_features(am3 PUBLIC cxx_std_11)
set_target_properties(am3 PROPERTIES CXX_EXTENSIONS OFF CXX_STANDARD_REQUIRED ON)

target_link_libraries(am3 PUBLIC Eigen3::Eigen GSL::gsl GSL::gslcblas OpenMP::OpenMP_CXX)
if(MATH_LIBRARY)
    target_link_libraries(am3 PUBLIC ${MATH_LIBRARY})
endif()

target_include_directories(
    am3 PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

# installation stuff
install(TARGETS am3 DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT Runtime EXPORT AM3Targets)
install(DIRECTORY include/AM3 DESTINATION ${CMAKE_INSTALL_INCLUDEDIR} COMPONENT Development)
include(CMakePackageConfigHelpers)
write_basic_package_version_file(
    AM3ConfigVersion.cmake
    VERSION ${PACKAGE_VERSION}
    COMPATIBILITY SameMajorVersion
)
install(
    EXPORT AM3Targets
    FILE AM3Targets.cmake
    NAMESPACE AM3::
    DESTINATION ${CMAKE_INSTALL_DATADIR}/cmake/AM3
)
# install the main Config file and the ConfigVersion file
install(
    FILES "AM3Config.cmake" "${CMAKE_CURRENT_BINARY_DIR}/AM3ConfigVersion.cmake"
    DESTINATION ${CMAKE_INSTALL_DATADIR}/cmake/AM3
)


add_subdirectory(src)
if (PYTHON)
    add_subdirectory(libpython)
endif()
