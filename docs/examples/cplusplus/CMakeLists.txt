cmake_minimum_required(VERSION 3.15...3.25)

project(AM3_EXAMPLE VERSION 0.1.0 LANGUAGES CXX)


# find AM3 to be able to link to it and its dependencies
# if you installed AM3 into a custom location, set 
# CMAKE_PREFIX_PATH=/path/to/am3 when calling cmake
find_package(AM3 CONFIG REQUIRED)

add_executable(TestAM3withCpp ./TestAM3withCpp.cc)
target_link_libraries(TestAM3withCpp PRIVATE AM3::am3)
