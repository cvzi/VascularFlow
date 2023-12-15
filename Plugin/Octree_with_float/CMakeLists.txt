enable_language(CXX)

find_package(CGAL 5.3 REQUIRED)
find_package(Boost 1.71 REQUIRED)

include(${CGAL_USE_FILE})

# ParaView 5.6 or later
# Paraview's macro to add the plugin. It takes care of all the vtk
# and paraview parts of the process, like link and integration
# in the UI

set(classes
  Octree_with_float)

set(private_headers
  Octree_with_float.h)

vtk_module_add_executable(Octree_with_float
  Octree_with_float.cxx Octree_with_float.h)


# Link with CGAL
target_link_libraries(Octree_with_float PRIVATE CGAL::CGAL  VTK::CommonColor)

# Set C++ standard 17
set(CMAKE_CXX_STANDARD 17)
target_compile_features(Octree_with_float PRIVATE cxx_std_17)
