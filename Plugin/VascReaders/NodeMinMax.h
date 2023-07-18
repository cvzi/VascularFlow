#ifndef NODEMINMAX_H
#define NODEMINMAX_H

#include "myTypes.h"

class NodeMinMax
{
public:
	NodeMinMax();
	NodeMinMax(NodeData* nodeData);

	void add(NodeData* nodeData);


	float healthy_flow_min;
	float damaged_flow_min;
	float healthy_flow_area_min;
	float damaged_flow_area_min;
	float average_healthy_flow_min;
	float average_damaged_flow_min;
	float max_healthy_flow_min;
	float max_damaged_flow_min;
	float radius_change_min;
	unsigned int inflow_edges_count_min;


	float healthy_flow_max;
	float damaged_flow_max;
	float healthy_flow_area_max;
	float damaged_flow_area_max;
	float average_healthy_flow_max;
	float average_damaged_flow_max;
	float max_healthy_flow_max;
	float max_damaged_flow_max;
	float radius_change_max;
	unsigned int inflow_edges_count_max;

};



#endif
