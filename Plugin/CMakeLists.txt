set(BUILD_SHARED_LIBS TRUE)

#Paraview's macro to add the plugin. It takes care of all the vtk
#and paraview parts of the process, like link and integration
#in the UI
if(ParaView_VERSION VERSION_LESS_EQUAL 5.6)
  ## ParaView 5.6
    add_subdirectory(Octree_with_float)
    add_subdirectory(VascularFlow)

else()
  ## ParaView 6.x
  vtk_module_scan(
    MODULE_FILES      "${CMAKE_CURRENT_SOURCE_DIR}/VascularFlow/vtk.module" "${CMAKE_CURRENT_SOURCE_DIR}/Octree_with_float/vtk.module"
    REQUEST_MODULES   Octree_with_float VascularFlow
    PROVIDES_MODULES  provided_modules)
  
  vtk_module_build(MODULES ${provided_modules})
  
  paraview_add_plugin(VascularOctree
    VERSION "1.0"
    MODULES VascularFlow)
endif()

