# export file, so other projects can use this via `find_package`
include(CMakeFindDependencyMacro)

# we need to find the external depedencies here
# essentially we need to repeat all the `find_package` calls from the build
# here as `find_dependency`
find_dependency(GSL REQUIRED)
find_dependency(Eigen3 REQUIRED)
find_dependency(OpenMP REQUIRED)
find_library(MATH_LIBRARY m)


# Include the auto-generated targets file
include("${CMAKE_CURRENT_LIST_DIR}/AM3Targets.cmake")
