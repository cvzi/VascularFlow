#include "VascCache.h"
#include "myTypes.h"


NodeData::NodeData(float healthy_flow, float damaged_flow, IntersectionData** involvedEdges, int involvedEdgesSize)
{
	this->healthy_flow = healthy_flow;
	this->damaged_flow = damaged_flow;
	this->involvedEdges = involvedEdges;
	this->involvedEdgesSize = involvedEdgesSize;
}

NodeData::NodeData()
{
	this->healthy_flow = 0;
	this->damaged_flow = 0;
	this->involvedEdges = nullptr;
	this->involvedEdgesSize = -1;
}

NodeData::~NodeData()
{
	delete this->involvedEdges;
}


