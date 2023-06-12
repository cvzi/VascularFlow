find_package(CGAL REQUIRED)

#Paraview's macro to add the plugin. It takes care of all the vtk
#and paraview parts of the process, like link and integration
#in the UI

## ParaView 6.0 or later
set(classes
  vtkVascReader)

vtk_module_add_module(VascReaders FORCE_STATIC
  CLASSES ${classes})

paraview_add_server_manager_xmls(
  XMLS  VascReader.xml)

# Link with CGAL
target_link_libraries(VascReaders PRIVATE CGAL::CGAL)

