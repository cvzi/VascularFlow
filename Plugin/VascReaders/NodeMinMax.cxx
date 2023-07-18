#include "VascCache.h"


NodeMinMax::NodeMinMax(float healthy_flow, float damaged_flow)
{
	this->healthy_flow = healthy_flow;
	this->damaged_flow = damaged_flow;
	this->healthy_flow_area = 0;
	this->damaged_flow_area = 0;
	this->radius_change = 0;
	this->average_healthy_flow = 0;
	this->average_damaged_flow = 0;
	this->max_healthy_flow = 0;
	this->max_damaged_flow = 0;
	this->inflow_edges_count = 0;
}

NodeMinMax::NodeMinMax()
{
	this->healthy_flow = 0;
	this->damaged_flow = 0;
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

