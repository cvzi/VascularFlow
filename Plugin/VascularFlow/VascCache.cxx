#include <stdio.h>

#include "VascCache.h"
#include "myTypes.h"


VascCache::VascCache() : node_data_map(), node_min_max_map()
{
	FileName = nullptr;

	rows = 0;
	radius = nullptr;
	flow_healthy = nullptr;
	flow_damaged = nullptr;
	radii_damaged = nullptr;

	octree = nullptr;
	BucketSize = 10;
	MinOctreeLevels = 1;
	shouldReloadOctree = true;
	shouldReloadCells = true;
	number_of_leaves = -1;
}

VascCache::~VascCache()
{
	ResetFileCompletely();
}



char* VascCache::GetFileName()
{
	return FileName;
}

void VascCache::SetFileName(char* newFileName)
{
	if (newFileName && FileName && strcmp(newFileName, FileName) == 0) {
		return;
	}
	this->FileName = newFileName;
	ResetFileCompletely();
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

void VascCache::SetMinOctreeLevels(int newMinOctreeLevels)
{
	if (newMinOctreeLevels <= 1) {
		newMinOctreeLevels = 1;
	}
	if (newMinOctreeLevels == this->MinOctreeLevels) {
		return;
	}

	this->MinOctreeLevels = newMinOctreeLevels;

	ResetOctreeCellsOnly();
}

void VascCache::SetCacheFilled() {
	shouldReloadCells = false;
	shouldReloadOctree = false;
}

bool VascCache::ShouldReloadOctree() {
	return shouldReloadOctree;
}

bool VascCache::ShouldReloadCells() {
	return shouldReloadCells;
}


void VascCache::ResetOctreeCellsOnly() {
	shouldReloadCells = true;

	number_of_leaves = -1;
	node_data_map.clear();
	node_min_max_map.clear();
}


void VascCache::ResetFileCompletely() {
	shouldReloadOctree = true;
	ResetOctreeCellsOnly();

	// Delete octre
	if (octree) {
		delete octree;
		octree = nullptr;
	}

	// Delete points and segments
	segments.clear();
	points.clear();

	// Delete scalar arrays
	if (radius) {
		free(radius);
		radius = nullptr;
	}
	if (flow_healthy) {
		free(flow_healthy);
		flow_healthy = nullptr;
	}
	if (flow_damaged) {
		free(flow_damaged);
		flow_damaged = nullptr;
	}

	if (radii_damaged) {
		free(radii_damaged);
		radii_damaged = nullptr;
	}
}




boost::shared_ptr<NodeData> VascCache::get_from_octree_cell(Node const& node) {
	auto iter = node_data_map.find(nodeId(node));
	if (iter == node_data_map.end()) {
		return nullptr;
	}
	else {
		return iter->second;
	}
}

boost::shared_ptr<NodeMinMax> VascCache::get_cell_min_max(Node const& node) {
	auto iter = node_min_max_map.find(nodeId(node));
	if (iter == node_min_max_map.end()) {
		return nullptr;
	}
	else {
		return iter->second;
	}
}