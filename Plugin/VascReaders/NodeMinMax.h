#ifndef NODEMINMAX_H
#define NODEMINMAX_H


class NodeMinMax
{
public:

	NodeMinMax(float healthy_flow, float damaged_flow);
	NodeMinMax();

	float healthy_flow;
	float damaged_flow;
	float healthy_flow_area;
	float damaged_flow_area;

	float average_healthy_flow;
	float average_damaged_flow;

	float max_healthy_flow;
	float max_damaged_flow;

	float radius_change;

	int inflow_edges_count;


private:
	size_t involvedEdgesSize;

};



#endif
