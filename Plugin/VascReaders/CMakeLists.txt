enable_language(CXX)

find_package(CGAL REQUIRED)
find_package(HDF5 REQUIRED COMPONENTS C)

include_directories(${HDF5_INCLUDE_DIRS})
include(${CGAL_USE_FILE})


include(CMakePrintHelpers)
cmake_print_variables(
  HDF5_FOUND
  HDF5_VERSION
  HDF5_INCLUDE_DIRS
)
cmake_print_variables(
  HDF5_DEFINITIONS
  HDF5_LIBRARIES
  HDF5_C_DEFINITIONS
)
cmake_print_variables(
  HDF5_C_INCLUDE_DIRS
  HDF5_C_LIBRARIES
  HDF5_C_COMPILER_EXECUTABLE
  HDF5_C_COMPILER_EXECUTABLE_NO_INTERROGATE
)


# ParaView 5.6 or later
# Paraview's macro to add the plugin. It takes care of all the vtk
# and paraview parts of the process, like link and integration
# in the UI

set(classes
  vtkVascReader
  VascCache
  NodeData
  NodeMinMax
  OctreeIterator)

set(private_headers
  myTypes.h
  VascCache.h
  NodeData.h
  NodeMinMax.h
  OctreeIterator.h)



vtk_module_add_module(VascReaders FORCE_STATIC
  SOURCES myTypes.cxx
  CLASSES ${classes}
  PRIVATE_HEADERS ${private_headers})


paraview_add_server_manager_xmls(
  XMLS  VascReader.xml)

# Include HDF headers
target_include_directories(VascReaders PRIVATE ${HDF5_INCLUDE_DIRS})

# Link with CGAL and HDF5
target_link_libraries(VascReaders PRIVATE CGAL::CGAL ${HDF5_LIBRARIES})

# Set C++ standard 17
set(CMAKE_CXX_STANDARD 17)
target_compile_features(VascReaders PRIVATE cxx_std_17)
