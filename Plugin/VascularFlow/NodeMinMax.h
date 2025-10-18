#ifndef NODEMINMAX_H
#define NODEMINMAX_H

#include "myTypes.h"

class NodeMinMax
{
public:
	NodeMinMax();
	NodeMinMax(NodeData* nodeData);

	void add(NodeData* nodeData);


	Real healthy_flow_min;
	Real damaged_flow_min;
	Real healthy_flow_area_min;
	Real damaged_flow_area_min;
	Real average_healthy_flow_min;
	Real average_damaged_flow_min;
	Real max_healthy_flow_min;
	Real max_damaged_flow_min;
	Real radius_change_min;
	unsigned int inflow_edges_count_min;
	Real area_diff_min;
	Real max_flow_change_min;
	Real avg_flow_change_min;
	Real flow_change_min;


	Real healthy_flow_max;
	Real damaged_flow_max;
	Real healthy_flow_area_max;
	Real damaged_flow_area_max;
	Real average_healthy_flow_max;
	Real average_damaged_flow_max;
	Real max_healthy_flow_max;
	Real max_damaged_flow_max;
	Real radius_change_max;
	unsigned int inflow_edges_count_max;
	Real area_diff_max;
	Real max_flow_change_max;
	Real avg_flow_change_max;
	Real flow_change_max;
};



#endif
