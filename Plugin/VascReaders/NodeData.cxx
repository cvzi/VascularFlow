#include "myTypes.h"
#include "NodeData.h"


NodeData::NodeData(float healthy_flow, float damaged_flow, std::list<IntersectionData*>* intersectionDataList)
{
	this->healthy_flow = healthy_flow;
	this->damaged_flow = damaged_flow;

	if (intersectionDataList->size() > 0) {
		this->involvedEdgesSize = intersectionDataList->size();
		this->involvedEdges = (IntersectionData**)malloc(this->involvedEdgesSize * sizeof(IntersectionData*));
		std::copy(intersectionDataList->begin(), intersectionDataList->end(), this->involvedEdges);
	}
	else {
		this->involvedEdges = nullptr;
		this->involvedEdgesSize = 0;
	}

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
	this->involvedEdgesSize = 0;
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
	if (this->involvedEdges && this->involvedEdgesSize > 0) {
		for (int i = 0; i < this->involvedEdgesSize; ++i) {
			delete this->involvedEdges[i];
		}
		free(this->involvedEdges);
	}
}

IntersectionData** NodeData::GetInvolvedEdges() const {
	return this->involvedEdges;
}

IntersectionData* NodeData::GetInvolvedEdge(size_t index) const {
	return this->involvedEdges[index];
}

void NodeData::SetInvolvedEdgesSize(size_t v) {
	this->involvedEdgesSize = v;
}

float NodeData::area_diff() const {
	return (this->damaged_flow_area + this->healthy_flow_area) > 0 ? (2 * (this->damaged_flow_area - this->healthy_flow_area) / (this->damaged_flow_area + this->healthy_flow_area)) : 0;
}

float NodeData::max_flow_change() const {
	return (this->max_damaged_flow + this->max_healthy_flow) > 0 ? (2 * (this->max_damaged_flow - this->max_healthy_flow) / (this->max_damaged_flow + this->max_healthy_flow)) : 0;
}

float NodeData::avg_flow_change() const {
	return (this->average_damaged_flow + this->average_healthy_flow) > 0 ? (2 * (this->average_damaged_flow - this->average_healthy_flow) / (this->average_damaged_flow + this->average_healthy_flow)) : 0;
}

float NodeData::flow_change() const {
	return (this->damaged_flow + this->healthy_flow) > 0 ? (2 * (this->damaged_flow - this->healthy_flow) / (this->damaged_flow + this->healthy_flow)) : 0;
}



size_t NodeData::InvolvedEdgesSize() const {
	return this->involvedEdgesSize;
}

