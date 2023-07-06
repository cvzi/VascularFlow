#include "VascCache.h"
#include "myTypes.h"
#include <stdio.h>
#include "vtkSetGet.h"

VascCache::VascCache() : node_data_map()
{
	FileName = nullptr;

	rows = 0;
	radius = nullptr;
	flow_healthy = nullptr;
	flow_damaged  = nullptr;
	radii_damaged = nullptr;

	octree = nullptr;
	BucketSize = 10;
	shouldReloadOctree = true;
	shoudReloadCells = true;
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

void VascCache::SetCacheFilled() {
	shoudReloadCells = false;
	shouldReloadOctree = false;
}

bool VascCache::ShouldReloadOctree() {
	return shouldReloadOctree;
}

bool VascCache::ShouldReloadCells() {
	return shoudReloadCells;
}


void VascCache::ResetOctreeCellsOnly() {
	shoudReloadCells = true;

	number_of_leaves = -1;
	node_data_map.clear();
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
