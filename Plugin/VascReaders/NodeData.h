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
	IntersectionData* GetInvolvedEdge(size_t index) const;
	size_t InvolvedEdgesSize() const;
	void SetInvolvedEdgesSize(size_t v);

	float healthy_flow;
	float damaged_flow;
	float healthy_flow_area;
	float damaged_flow_area;

	float average_healthy_flow;
	float average_damaged_flow;

	float max_healthy_flow;
	float max_damaged_flow;

	float radius_change;

	unsigned int inflow_edges_count;

	float area_diff() const;
	float max_flow_change() const;
	float avg_flow_change() const;
	float flow_change() const;


private:
	IntersectionData** involvedEdges;
	size_t involvedEdgesSize;

};



#endif
