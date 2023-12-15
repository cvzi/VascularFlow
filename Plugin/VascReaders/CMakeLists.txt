enable_language(CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)


find_package(CGAL 5.3 REQUIRED)
find_package(Boost 1.71 REQUIRED)

include(${CGAL_USE_FILE})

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

paraview_add_server_manager_xmls(XMLS VascReader.xml)

# Link with CGAL
target_link_libraries(VascReaders PRIVATE CGAL::CGAL)

# Set C++ standard 17
set(CMAKE_CXX_STANDARD 17)
target_compile_features(VascReaders PRIVATE cxx_std_17)
