#include <limits>

#include "myTypes.h"


NodeMinMax::NodeMinMax()
{
	this->healthy_flow_min = std::numeric_limits<float>::max();
	this->damaged_flow_min = std::numeric_limits<float>::max();
	this->healthy_flow_area_min = std::numeric_limits<float>::max();
	this->damaged_flow_area_min = std::numeric_limits<float>::max();
	this->radius_change_min = std::numeric_limits<float>::max();
	this->average_healthy_flow_min = std::numeric_limits<float>::max();
	this->average_damaged_flow_min = std::numeric_limits<float>::max();
	this->max_healthy_flow_min = std::numeric_limits<float>::max();
	this->max_damaged_flow_min = std::numeric_limits<float>::max();
	this->inflow_edges_count_min = std::numeric_limits<unsigned int>::max();

	this->healthy_flow_max = std::numeric_limits<float>::lowest();
	this->damaged_flow_max = std::numeric_limits<float>::lowest();
	this->healthy_flow_area_max = std::numeric_limits<float>::lowest();
	this->damaged_flow_area_max = std::numeric_limits<float>::lowest();
	this->radius_change_max = std::numeric_limits<float>::lowest();
	this->average_healthy_flow_max = std::numeric_limits<float>::lowest();
	this->average_damaged_flow_max = std::numeric_limits<float>::lowest();
	this->max_healthy_flow_max = std::numeric_limits<float>::lowest();
	this->max_damaged_flow_max = std::numeric_limits<float>::lowest();
	this->inflow_edges_count_max = 0;
}

NodeMinMax::NodeMinMax(NodeData* nodeData)
{
	this->healthy_flow_min = nodeData->healthy_flow;
	this->damaged_flow_min = nodeData->damaged_flow;
	this->healthy_flow_area_min = nodeData->healthy_flow_area;
	this->damaged_flow_area_min = nodeData->damaged_flow_area;
	this->radius_change_min = nodeData->radius_change;
	this->average_healthy_flow_min = nodeData->average_healthy_flow;
	this->average_damaged_flow_min = nodeData->average_damaged_flow;
	this->max_healthy_flow_min = nodeData->max_healthy_flow;
	this->max_damaged_flow_min = nodeData->max_damaged_flow;
	this->inflow_edges_count_min = nodeData->inflow_edges_count;

	this->healthy_flow_max = nodeData->healthy_flow;
	this->damaged_flow_max = nodeData->damaged_flow;
	this->healthy_flow_area_max = nodeData->healthy_flow_area;
	this->damaged_flow_area_max = nodeData->damaged_flow_area;
	this->radius_change_max = nodeData->radius_change;
	this->average_healthy_flow_max = nodeData->average_healthy_flow;
	this->average_damaged_flow_max = nodeData->average_damaged_flow;
	this->max_healthy_flow_max = nodeData->max_healthy_flow;
	this->max_damaged_flow_max = nodeData->max_damaged_flow;
	this->inflow_edges_count_max = nodeData->inflow_edges_count;
}

void NodeMinMax::add(NodeData* nodeData) {

	if (nodeData->healthy_flow < this->healthy_flow_min) {
		this->healthy_flow_min = nodeData->healthy_flow;
	}
	if (nodeData->damaged_flow < this->damaged_flow_min) {
		this->damaged_flow_min = nodeData->damaged_flow;
	}
	if (nodeData->healthy_flow_area < this->healthy_flow_area_min) {
		this->healthy_flow_area_min = nodeData->healthy_flow_area;
	}
	if (nodeData->damaged_flow_area < this->damaged_flow_area_min) {
		this->damaged_flow_area_min = nodeData->damaged_flow_area;
	}
	if (nodeData->radius_change < this->radius_change_min) {
		this->radius_change_min = nodeData->radius_change;
	}
	if (nodeData->average_healthy_flow < this->average_healthy_flow_min) {
		this->average_healthy_flow_min = nodeData->average_healthy_flow;
	}
	if (nodeData->average_damaged_flow < this->average_damaged_flow_min) {
		this->average_damaged_flow_min = nodeData->average_damaged_flow;
	}
	if (nodeData->max_healthy_flow < this->max_healthy_flow_min) {
		this->max_healthy_flow_min = nodeData->max_healthy_flow;
	}
	if (nodeData->max_damaged_flow < this->max_damaged_flow_min) {
		this->max_damaged_flow_min = nodeData->max_damaged_flow;
	}
	if (nodeData->inflow_edges_count < this->inflow_edges_count_min) {
		this->inflow_edges_count_min = nodeData->inflow_edges_count;
	}

	if (nodeData->healthy_flow > this->healthy_flow_max) {
		this->healthy_flow_max = nodeData->healthy_flow;
	}
	if (nodeData->damaged_flow > this->damaged_flow_max) {
		this->damaged_flow_max = nodeData->damaged_flow;
	}
	if (nodeData->healthy_flow_area > this->healthy_flow_area_max) {
		this->healthy_flow_area_max = nodeData->healthy_flow_area;
	}
	if (nodeData->damaged_flow_area > this->damaged_flow_area_max) {
		this->damaged_flow_area_max = nodeData->damaged_flow_area;
	}
	if (nodeData->radius_change > this->radius_change_max) {
		this->radius_change_max = nodeData->radius_change;
	}
	if (nodeData->average_healthy_flow > this->average_healthy_flow_max) {
		this->average_healthy_flow_max = nodeData->average_healthy_flow;
	}
	if (nodeData->average_damaged_flow > this->average_damaged_flow_max) {
		this->average_damaged_flow_max = nodeData->average_damaged_flow;
	}
	if (nodeData->max_healthy_flow > this->max_healthy_flow_max) {
		this->max_healthy_flow_max = nodeData->max_healthy_flow;
	}
	if (nodeData->max_damaged_flow > this->max_damaged_flow_max) {
		this->max_damaged_flow_max = nodeData->max_damaged_flow;
	}
	if (nodeData->inflow_edges_count > this->inflow_edges_count_max) {
		this->inflow_edges_count_max = nodeData->inflow_edges_count;
	}

}



