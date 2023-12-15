## VascReaders

A reader for vascular network data from hdf5 files. Octrees...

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

### Plugin requirements

* Boost library: Tested with version 1.71 and 1.82.0. I didn't check the minimal version, but I observed that TODO version is not supported.
* CGAL minimum version 5.3 (earlier versions don't support octrees at all)
* ParaView: Tested with version 5.6 and 5.11.

The plugin uses the execution policies from C++17 e.g. `std::execution::par`. As per this table https://stackoverflow.com/a/77563340/ it requires at least GCC 9.
For older GCC the parallelization can easily be removed from the code by removing the `#include <execution>` header and removing the `std::execution::par_unseq` from the two lines that use it like this: `std::for_each(std::execution::par_unseq, tr.begin(), tr.end(), ...` is changed into `std::for_each(tr.begin(), tr.end(), ...`

### Building the Plugin

To build a plugin, use CMake and provide the location of the [CGAL library](https://github.com/CGAL/cgal/releases/tag/v5.6) with `CGAL_DIR`. For example:
```
  cd <path-to-build-dir>
  cmake -DCGAL_DIR=~/CGAL/releases/CGAL-4.9/cmake/platforms/release -DParaView_DIR=<PATH-TO-Paraview-DIR> <path-to-dir-containing-plugin's-CMakeLists.txt>
  make
```

Until Paraview 5.6.0 (included), the variable `Paraview_DIR` is simply the build directory, where the file `ParaViewConfig.cmake` can be found. 

> **_NOTE:_** **Be careful to use the same version of Qt when compiling the plugin and when compiling Paraview.**

### Loading the Plugin in Paraview

Launch Paraview, go to `Tools->Manage Plugins` and click on `Load New`. Select the library file of your plugin in the list, and click `Close`.
Your plugin is now ready to use!
You can now open a `.hdf5` file from the `File` -> `Open` menu

> **_NOTE:_** **Since a Paraview plugin can only be loaded within the same version of Paraview that it was built with, a developer version of Paraview is required**

### Further Information

This project is based on the tutorial and code at https://github.com/CGAL/cgal-paraview-plugins

You can find further information on VTK and Paraview on their [wiki](https://vtk.org/Wiki/VTK/) and [documentation](https://vtk.org/documentation/) pages. For CGAL questions or issues, you can use the channels described on [this page](https://www.cgal.org/mailing_list.html) as well as the issues of this Github repository.

