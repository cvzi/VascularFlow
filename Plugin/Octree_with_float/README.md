## Octree_with_float

This interactive program is based on an early version of the plugin and was used for visual debugging.
It highlights the intersections between an octree cell and the blood vessels that may intersect the octree cell.
It needs to be started independently and runs without ParaView.

The file name of the dataset is hardcoded in the source code, line 686.

Keyboard controls to move in the octree:
`x`/`X` to move in x direction
`y`/`Y` to move in y direction
`z`/`Z` to move in z direction
`c` to move to the first child node
`p` to move to the parent node
Other controls:
`g` to visualize the edges
`o` to return to the origin (0,0,0)
`i` to only show edges that flow into a cell
