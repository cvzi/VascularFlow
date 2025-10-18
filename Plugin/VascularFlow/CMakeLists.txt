enable_language(CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)


find_package(CGAL 5.3 REQUIRED)
find_package(Boost 1.71 REQUIRED)

include(${CGAL_USE_FILE})


if(ParaView_VERSION VERSION_LESS_EQUAL 5.6)
  # ParaView 5.6
  include(${VTK_USE_FILE})

  add_paraview_plugin(VascularFlow "1.0"
    SERVER_MANAGER_XML VascularOctree.xml
    SERVER_MANAGER_SOURCES
      vtkVascularOctree.cxx
    SOURCES
      VascCache.cxx
      NodeData.cxx
      NodeMinMax.cxx
      OctreeIterator.cxx
      myTypes.cxx
    )

  # Set C++ standard 17
  target_compile_features(VascularFlow PRIVATE cxx_std_17)

  # Link with CGAL
  target_link_libraries(VascularFlow PRIVATE CGAL::CGAL)

  # Include missing vtkhdf5 headers
  # See https://discourse.paraview.org/t/compile-a-reader-plugin-using-hdf5/1864
  target_include_directories(VascularFlow PRIVATE
   /opt/paraviewopenfoam56/include/paraview-5.6/vtkhdf5
   /opt/paraviewopenfoam56/include/paraview-5.6/vtkhdf5/src)


  # TODO can this be removed?
  target_compile_definitions(VascularFlow PRIVATE
    ISOTROPICREMESHINGFILTERS_EXPORT=
    CGAL_ISOTROPIC_REMESHING_NO_MODULE)
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++17")
else()
  # ParaView 5.7 or later
  # Paraview's macro to add the plugin. It takes care of all the vtk
  # and paraview parts of the process, like link and integration
  # in the UI

  set(classes
    vtkVascularOctree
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

  vtk_module_add_module(VascularFlow FORCE_STATIC
    SOURCES myTypes.cxx
    CLASSES ${classes}
    PRIVATE_HEADERS ${private_headers})

  paraview_add_server_manager_xmls(XMLS VascularOctree.xml)

  # Link with CGAL
  target_link_libraries(VascularFlow PRIVATE CGAL::CGAL)

  # Set C++ standard 17
  target_compile_features(VascularFlow PRIVATE cxx_std_17)
endif()