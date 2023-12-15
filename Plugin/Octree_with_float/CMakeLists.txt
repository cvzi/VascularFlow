enable_language(CXX)

find_package(CGAL 5.3 REQUIRED)
find_package(Boost 1.71 REQUIRED)

include(${CGAL_USE_FILE})

if(ParaView_VERSION VERSION_LESS_EQUAL 5.6)
  # ParaView 5.6
  include(${VTK_USE_FILE})

  ADD_EXECUTABLE(Octree_with_float
    Octree_with_float.cxx 
    Octree_with_float.h)

  # Set C++ standard 17
  target_compile_features(Octree_with_float PRIVATE cxx_std_17)

  # Link with CGAL
  target_link_libraries(Octree_with_float PRIVATE CGAL::CGAL ${VTK_LIBRARIES})


  # Include missing vtkhdf5 headers
  # See https://discourse.paraview.org/t/compile-a-reader-plugin-using-hdf5/1864
  target_include_directories(Octree_with_float PRIVATE
   /opt/paraviewopenfoam56/include/paraview-5.6/vtkhdf5
   /opt/paraviewopenfoam56/include/paraview-5.6/vtkhdf5/src)



  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++17")
else()
  # ParaView 5.7 or later
  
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

endif()