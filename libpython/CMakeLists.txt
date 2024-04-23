find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
find_package(pybind11 REQUIRED)

pybind11_add_module(pyam3 python_interface.cc)
set_target_properties(pyam3 PROPERTIES OUTPUT_NAME am3)
target_link_libraries(pyam3 PUBLIC am3)

install(TARGETS pyam3 DESTINATION . COMPONENT Python)
target_compile_definitions(pyam3 PRIVATE AM3_VERSION="${AM3_VERSION}")
