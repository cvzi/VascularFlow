#ifndef VASCCACHE_H
#define VASCCACHE_H

#include "myTypes.h"

#include <vtkPoints.h>
#include <vtkNew.h>
#include <vtkFloatArray.h>
#include <vtkIntArray.h>
#include <vtkCellArray.h>

class VascCache
{
public:

	VascCache();
	~VascCache();

	char* GetFileName();
	void SetFileName(char* newFileName);
	void SetBucketSize(int newBucketSize);

	// File specific data

	std::vector<Segment> segments;
	Point_set points;
	float* radius, *flow_healthy, *flow_damaged;

	// Octree specific data

	Octree* octree;

	// Cell specific data
	MapNodeIdToNodeData node_data_map;

	vtkNew<vtkCellArray> all_cells;
	vtkNew<vtkPoints> all_vtk_points;

	vtkNew<vtkFloatArray> healthy_flow_cell_array;
	vtkNew<vtkFloatArray> damaged_flow_cell_array;
	vtkNew<vtkFloatArray> changed_flow_cell_array;
	vtkNew<vtkIntArray> segment_count_cell_array;
	vtkNew<vtkIntArray> depth_cell_array;


	bool ShouldReloadOctree();
	bool ShouldReloadCells();

private:
	int BucketSize;
	char* FileName;

	bool shouldReloadOctree;
	bool shoudReloadCells;


	void ResetOctreeCellsOnly();
	void ResetOctreeCompletly();
};
#endif
