#include "VascCache.h"
#include "myTypes.h"


NodeData::NodeData(float healthy_flow, float damaged_flow, std::list<IntersectionData*>* intersectionDataList)
{
	this->healthy_flow = healthy_flow;
	this->damaged_flow = damaged_flow;

	this->involvedEdgesSize = intersectionDataList->size();
	this->involvedEdges = (IntersectionData**)malloc(this->involvedEdgesSize * sizeof(IntersectionData*));
	std::copy(intersectionDataList->begin(), intersectionDataList->end(), this->involvedEdges);

	this->healthy_flow_area = 0;
	this->damaged_flow_area = 0;
	this->radius_change = 0;
	this->average_healthy_flow = 0;
	this->average_damaged_flow = 0;
	this->max_healthy_flow = 0;
	this->max_damaged_flow = 0;
	this->inflow_edges_count = 0;
}

NodeData::NodeData()
{
	this->healthy_flow = 0;
	this->damaged_flow = 0;
	this->involvedEdges = nullptr;
	this->involvedEdgesSize = -1;
	this->healthy_flow_area = 0;
	this->damaged_flow_area = 0;
	this->radius_change = 0;
	this->average_healthy_flow = 0;
	this->average_damaged_flow = 0;
	this->max_healthy_flow = 0;
	this->max_damaged_flow = 0;
	this->inflow_edges_count = 0;
}

NodeData::~NodeData()
{
	if (this->involvedEdges && this->involvedEdgesSize > -1) {
		
		for (int i = 0; i < this->involvedEdgesSize; ++i) {
			delete this->involvedEdges[i];
		}
		free(this->involvedEdges);
	}
}

IntersectionData** NodeData::GetInvolvedEdges() const {
	return this->involvedEdges;
}

IntersectionData* NodeData::GetInvolvedEdge(int index) const {
	return this->involvedEdges[index];
}

void NodeData::SetInvolvedEdgesSize(int v) {
	this->involvedEdgesSize = v;
}


int NodeData::InvolvedEdgesSize() const {
	return this->involvedEdgesSize;
}

