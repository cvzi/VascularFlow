## VascReaders

Reads a vascular network data from an hdf5 file and generates an octree.

### Plugin requirements

* cmake version 3.11 or higher
* Boost library version 1.71 or higher
* CGAL version 5.3 or higher
* ParaView: Tested with version 5.6 and 5.11.

The plugin uses the execution policies from C++17 e.g. `std::execution::par`. As per this table https://stackoverflow.com/a/77563340/ it requires at least GCC 9.
For older GCC versions, that don't provide the header `#include <execution>`, the parallelization is automatically disabled and the loops run sequentially.

> **_NOTE:_** **Since a Paraview plugin can only be loaded within the same version of Paraview that it was built with, a developer version of Paraview is required**

### Building Paraview from Sources

If you don't have a Paraview build yet, you can build it from sources:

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

To build the plugin, use CMake and provide the location of the [CGAL library](https://github.com/CGAL/cgal/releases/tag/v5.6) with `CGAL_DIR`. For example:
```
  cd <path-to-build-dir>
  cmake -DCGAL_DIR=~/CGAL/releases/CGAL-5.6/cmake/platforms/release -DParaView_DIR=<PATH-TO-Paraview-DIR> <path-to-dir-containing-plugin's-CMakeLists.txt>
  make
```

You can switch between using `float` and `double` floating point precision with the cmake option `USE_DOUBLE_PRECISION`. To enable `double` precision, add `-DUSE_DOUBLE_PRECISION=ON` to the cmake command.

Until Paraview 5.6.0 (included), the variable `Paraview_DIR` is simply the build directory, where the file `ParaViewConfig.cmake` can be found. 

> **_NOTE:_** **Be careful to use the same version of Qt when compiling the plugin and when compiling Paraview.**


### Loading the Plugin in Paraview
Launch Paraview, go to `Tools->Manage Plugins` and click on `Load New`. Select the library file of your plugin in the list, and click `Close`. The library file should be in `{BUILD_DIR}/bin/paraview-5.11/plugins/VascReader/Release/`

You can now open a `.hdf5` file from the `File` -> `Open` menu.

You can find a sample file with a small vascular network at `sample/fake-5gen-3D.h5`, this network doesn't contain simulation results, but random data for testing.

### Interaction with the Plugin

Once the plugin is loaded, you can open a `.hdf5` file from the `File` -> `Open` menu.

In the `Properties` panel, press Apply to generate the octree. The octree will appear in the 3D view.

You can configure the plugin further in the `Properties` panel:

**Bucket size**:
The bucket size is the number of vertices in each octree leaf.

**Filter by value/by percent**:
When enabled, the reader will filter the octree cells with an interval query on the octree.
The filtering is done before the data is converted into VTK objects and send to Paraview.
It can reduce the memory consumption and speed up the rendering, but it also means the filtered data cannot be accessed in Paraview.
Alternatively, you can disable this option and use one of Paraview's built-in filters to filter the octree cells or hide octree cells with transparency.

**Max. octree level**:
The maximum octree level to show. At 0 (default) all levels are shown. If you use this, the above filter does not apply.

**Show edges until octree level**:
Shows some of the edges of vascular network segments until the specified octree level. This can help to visualize the vascular network structure. The edges can be turned into 3D tubes with ParaView's TubeFilter.
If you enable this, you also have to enable the "eye" icon next to "Edges" in the pipeline browser to actually render the edges.

**Show only a subtree**
Specify a point in space, and the octree cell containing this point will be used as the root of a subtree to display. With the *parents* slider you can also choose to show some of the parent nodes.

**Move octree**
For some datasets, one corner of the octree might be placed directly on the origin or the first octree division is placed on one of the large edges of the vascular network. This can make it difficult to see the octree structure, especially if a coordinate-grid is shown. You can use this option to move the octree away from the origin. You supply a single point, that is added to the octree as its first point to infuence the outer cube of the octree.


### Further Information

This project is based on the tutorial and code at https://github.com/CGAL/cgal-paraview-plugins

You can find further information on VTK and Paraview on their [wiki](https://vtk.org/Wiki/VTK/) and [documentation](https://vtk.org/documentation/) pages.
For infomration on CGAL, see https://www.cgal.org/.
