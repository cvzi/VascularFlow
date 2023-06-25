#ifndef VASCCACHE_H
#define VASCCACHE_H

#include <vtkPoints.h>
#include <vtkNew.h>
#include <vtkIntArray.h>
#include <vtkCellArray.h>
#include <vtk_hdf5.h>

#include "myTypes.h"

class VascCache
{
public:

	VascCache();
	~VascCache();

	char* GetFileName();
	void SetFileName(char* newFileName);
	void SetBucketSize(int newBucketSize);
	void SetMinOctreeLevels(int newMinOctreeLevels);

	// File specific data
	std::vector<Segment> segments;
	Point_set points;
	Real* radius, *flow_healthy, *flow_damaged, *radii_damaged;
	hsize_t rows;


	// Octree specific data
	Octree* octree;

	// Cell specific data
	int number_of_leaves;
	MapNodeIdToNodeData node_data_map;
	MapNodeIdToNodeMinMax node_min_max_map;

	void SetCacheFilled();
	bool ShouldReloadOctree();
	bool ShouldReloadCells();
	void ResetFileCompletely();

	boost::shared_ptr<NodeData> get_from_octree_cell(Node const& node);
	boost::shared_ptr<NodeMinMax> get_cell_min_max(Node const& node);
private:
	int BucketSize;
	int MinOctreeLevels;
	char* FileName;

	bool shouldReloadOctree;
	bool shouldReloadCells;


	void ResetOctreeCellsOnly();

};
#endif
