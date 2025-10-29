# Loads geometry and scalar values of a vascular network from a HDF5 file
# for direct visualization of the geometry and blood flow in ParaView.
# This code can be copy&pasted into a "ProgrammableSource" in ParaView.
# Cange the directory and filename variables below and then put the code
# in the upper text box of a "ProgrammableSource" and select vtkPolyData
# as the Output Data Set Type.
# Press "Apply" to run the code and show the vascular network.
# To visualize tubes instead of edges, add a TubeFilter to the pipeline,
# Set "Vary Radius" to "By Scalar" and "Radius Factor" to ~3


import logging
import numpy
import vtk
import h5py

directory = "/home/vascular/sample/"
filename = directory + "fake-5gen-3D.h5"


with h5py.File(filename, "r") as f:
    # List all groups (group names can vary by dataset)
    logging.debug("Groups: %s" % f.keys())

    # Load the geometric data
    GEOM_ARRAY = f["GEOM_GROUP"]["GEOM_ARRAY"]
    numberOfEdges = GEOM_ARRAY.len()

    # Allocate containers for the vtkPolyData
    vtkpoints = vtk.vtkPoints()
    vtkpoints.SetNumberOfPoints(numberOfEdges * 2)
    output.SetPoints(vtkpoints)
    output.AllocateExact(numberOfEdges, 0)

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
    # Array names differ by dataset, we check for the two common possibilities
    # If the dataset contains damaged flows, those can be visualized as well by changing the name here
    if "HEALTHY_FLOWS_ARRAY" in f["FLOW_GROUP"]:
        HEALTHY_FLOWS_ARRAY = f["FLOW_GROUP"]["HEALTHY_FLOWS_ARRAY"]
    elif "HEALTHY_FLOW_ARRAY" in f["FLOW_GROUP"]:
        HEALTHY_FLOWS_ARRAY = f["FLOW_GROUP"]["HEALTHY_FLOW_ARRAY"]
    else:
        logging.error("No flow data found in HDF5 file, setting all flows to zero.")
        logging.error("Check the dataset file for the correct name of the flow array.")
        HEALTHY_FLOWS_ARRAY = numpy.zeros(numberOfEdges)

    # Output scalar values as cell data and point data
    output.CellData.append(numpy.array(HEALTHY_FLOWS_ARRAY), "Flow")
    output.PointData.append(radiusArray.flatten(), "Radius")
