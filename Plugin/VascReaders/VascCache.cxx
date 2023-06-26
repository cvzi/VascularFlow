#include "VascCache.h"
#include "myTypes.h"
#include <stdio.h>
#include "vtkSetGet.h"

VascCache::VascCache()
{
	FileName = nullptr;
	radius = nullptr;
	flow_healthy = nullptr;
	flow_damaged  = nullptr;

	octree = nullptr;
	BucketSize = 10;
	shouldReloadOctree = true;
	shoudReloadCells = true;
	node_data_map = MapNodeIdToNodeData();
}

VascCache::~VascCache()
{
	delete octree;
}



char* VascCache::GetFileName()
{
	return FileName;
}

void VascCache::SetFileName(char* newFileName)
{
	if (newFileName && FileName && strcmp(newFileName, FileName)) {
		return;
	}
	this->FileName = newFileName;
	ResetOctreeCompletly();
}

void VascCache::SetBucketSize(int newBucketSize)
{
	if (newBucketSize < 0) {
		newBucketSize = 1;
	}
	if (newBucketSize == this->BucketSize) {
		return;
	}

	this->BucketSize = newBucketSize;

	ResetOctreeCellsOnly();
}

bool VascCache::ShouldReloadOctree() {
	return shouldReloadOctree;
}

bool VascCache::ShouldReloadCells() {
	return shoudReloadCells;
}


void VascCache::ResetOctreeCellsOnly() {
	shoudReloadCells = true;
	all_cells.Reset();
	all_vtk_points.Reset();

	node_data_map = MapNodeIdToNodeData();
	healthy_flow_cell_array.Reset();
	damaged_flow_cell_array.Reset();
	changed_flow_cell_array.Reset();
	segment_count_cell_array.Reset();
	depth_cell_array.Reset();

}


void VascCache::ResetOctreeCompletly() {
	shouldReloadOctree = true;
	if (octree) {
		delete octree;
		octree = nullptr;
	}
	if (radius) {
		delete[] radius;
		radius = nullptr;
	}
	if (flow_healthy) {
		delete[] flow_healthy;
		flow_healthy = nullptr;
	}
	if (flow_damaged) {
		delete[] flow_damaged;
		flow_damaged = nullptr;
	}	


	// Delete points and segments
	segments.clear();
	points.clear();


	ResetOctreeCellsOnly();
}