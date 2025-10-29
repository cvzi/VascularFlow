# Loads geometry and scalar values of a vascular network from a HDF5 file
# for direct visualization of the geometry and blood flow in ParaView.
# This code can be copy&pasted into a "ProgrammableSource" in ParaView.
# Cange the directory and filename variables below and then put the code
# in the upper text box of a "ProgrammableSource" and select vtkPolyData
# as the Output Data Set Type.
# Press "Apply" to run the code and show the vascular network.
# To visualize tubes instead of edges, add a TubeFilter to the pipeline,
# Set "Vary Radius" to "By Scalar" and "Radius Factor" to ~3


import numpy
import vtk
import h5py

directory = "C:\\Users\\cuzi\\Dropbox\\Uni\\Praktikum\\"
filename = directory + "6gen_data2D.h5"

with h5py.File(filename, "r") as f:
    # List all groups (group names can vary by dataset)
    print("Groups: %s" % f.keys())

    # Load the geometric data
    GEOM_ARRAY = f["GEOM_GROUP"]["GEOM_ARRAY"]
    numberOfEdges = GEOM_ARRAY.len()

    # Output geometry as vtkPolyData
    vtkpoints = vtk.vtkPoints()
    vtkpoints.SetNumberOfPoints(numberOfEdges * 2)
    output.SetPoints(vtkpoints)

    output.Allocate(numberOfEdges, 1)

    # Convert the edges to vtkPolyLine
    pointIndex = 0
    radiusArray = numpy.empty((numberOfEdges, 2))
    for edgeIndex in range(numberOfEdges):
        x0, y0, z0, x1, y1, z1, r = GEOM_ARRAY[edgeIndex]
        radiusArray[edgeIndex] = [r, r]
        vtkpoints.InsertPoint(
            pointIndex,
            x0,
            y0,
            z0,
        )
        pointIndex += 1
        vtkpoints.InsertPoint(
            pointIndex,
            x1,
            y1,
            z1,
        )
        pointIndex += 1

        vtkpolyline = vtk.vtkPolyLine()
        vtkpolyline.GetPointIds().SetNumberOfIds(2)
        vtkpolyline.GetPointIds().SetId(0, pointIndex - 2)
        vtkpolyline.GetPointIds().SetId(1, pointIndex - 1)

        output.InsertNextCell(vtkpolyline.GetCellType(), vtkpolyline.GetPointIds())

    # Read the desired scalar values from HDF5
    HEALTHY_FLOWS_ARRAY = f["FLOW_GROUP"]["HEALTHY_FLOWS_ARRAY"]

    # Output into ParaView pipeline
    output.CellData.append(numpy.array(HEALTHY_FLOWS_ARRAY), "Flow")
    output.PointData.append(radiusArray.flatten(), "Radius")


import numpy
import vtk
import h5py


directory = "/home/vascular/sample/"
filename = directory + "fake-5gen-3D.h5"


with h5py.File(filename, "r") as f:
    # List all groups (group names can vary by dataset)
    print("Groups: %s" % f.keys())

    # Load the geometric data
    GEOM_ARRAY = f["GEOM_GROUP"]["GEOM_ARRAY"]
    numberOfEdges = GEOM_ARRAY.len()

    vtkpoints = vtk.vtkPoints()

    output.SetPoints(vtkpoints)

    output.Allocate(numberOfEdges, 1)


    pointIndex = 0
    radiusArray = numpy.empty((numberOfEdges, 2))
    for edgeIndex in range(numberOfEdges):
        x0, y0, z0, x1, y1, z1, r = GEOM_ARRAY[edgeIndex]
        radiusArray[edgeIndex] = [r, r]
        vtkpoints.InsertPoint(
            pointIndex,
            x0,
            y0,
            z0,
        )
        pointIndex += 1
        vtkpoints.InsertPoint(
            pointIndex,
            x1,
            y1,
            z1,
        )
        pointIndex += 1

        vtkpolyline = vtk.vtkPolyLine()
        vtkpolyline.GetPointIds().SetNumberOfIds(2)
        vtkpolyline.GetPointIds().SetId(0, pointIndex - 2)
        vtkpolyline.GetPointIds().SetId(1, pointIndex - 1)

        output.InsertNextCell(vtkpolyline.GetCellType(), vtkpolyline.GetPointIds())


    HEALTHY_FLOWS_ARRAY = f["FLOW_GROUP"]["HEALTHY_FLOW_ARRAY"]


    output.CellData.append(numpy.array(HEALTHY_FLOWS_ARRAY), "Flow")
    output.PointData.append(radiusArray.flatten(), "Radius")
