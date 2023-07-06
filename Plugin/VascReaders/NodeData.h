#ifndef NODEDATA_H
#define NODEDATA_H

#include "myTypes.h"


typedef struct IntersectionData
{
	size_t segmentIndex;
	float length;
	float radius;
} IntersectionData;

class NodeData
{
public:

	NodeData(float healthy_flow, float damaged_flow, std::list<IntersectionData*>* intersectionDataList);
	NodeData();
	~NodeData();
	IntersectionData** GetInvolvedEdges() const;
	IntersectionData* GetInvolvedEdge(int index) const;
	int InvolvedEdgesSize() const;
	void SetInvolvedEdgesSize(int v);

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
	IntersectionData** involvedEdges;
	int involvedEdgesSize;

};



#endif
