## Creating a CGAL Plugin for Paraview

This page is a tutorial detailing the creation of a CGAL plugin for the data analysis and visualization software [Paraview](https://www.paraview.org/). The different steps of the process are illustrated using code from a CGAL plugin that can run CGAL's [isotropic remeshing](https://doc.cgal.org/latest/Polygon_mesh_processing/index.html#title7) algorithm on a triangle mesh given as a `vtkPolyData` object. This repository contains all the necessary source files related to the example plugin such that you can compile, run, and tweak it as you desire.

<p align="center">
<img src="https://github.com/CGAL/cgal-web/blob/32cafb5a4b24fac3f48b2b18ec15b9ab0b37b796/images/bull_remeshed.png" alt="drawing" width="750"/>
</p>

> **_NOTE:_** **Since a Paraview plugin can only be loaded within the same version of Paraview that it was built with, a developer version of Paraview is required. Furthermore, this example plugin and tutorial is restricted to versions 5.6 or earlier of Paraview due to a change of API.**

### Building Paraview from Sources

First, obtain Paraview's sources from [the official repository](https://gitlab.kitware.com/paraview/paraview). You can either directly download the release 5.6, or clone the repository and check out the tag `5.6`. Note that if you chose to clone the repository, you will also need to update the submodules. To do so, go to the source directory, and run:

```
git submodule update --init --recursive
```

You can now create a build directory, and build Paraview:
```
mkdir <path-to-your-build-directory>
cd <path-to-your-build-directory>
cmake <path-to-Paraview-sources>
make
```

### Building the Plugin

To build a plugin, use CMake and provide the location of the CGAL library with `CGAL_DIR`. For example:
```
  cd <path-to-build-dir>
  cmake -DCGAL_DIR=~/CGAL/releases/CGAL-4.9/cmake/platforms/release -DParaView_DIR=<PATH-TO-Paraview-DIR> <path-to-dir-containing-plugin's-CMakeLists.txt>
  make
```

Until Paraview 5.6.0 (included), the variable `Paraview_DIR` is simply the build directory, where the file `ParaViewConfig.cmake` can be found. 

> **_NOTE:_** **Be careful to use the same version of Qt when compiling the plugin and when compiling Paraview.**

### Loading the Plugin in Paraview

Launch Paraview, go to `Tools->Manage Plugins` and click on `Load New`. Select the library file of your plugin in the list, and click `Close`. The plugin should appear in the `Filter List`. Your plugin is now ready to use!

### Further Information

You can find further information on VTK and Paraview on their [wiki](https://vtk.org/Wiki/VTK/) and [documentation](https://vtk.org/documentation/) pages. For CGAL questions or issues, you can use the channels described on [this page](https://www.cgal.org/mailing_list.html) as well as the issues of this Github repository.
