#ifndef NODEDATA_H
#define NODEDATA_H

#include "myTypes.h"


typedef struct IntersectionData
{
	size_t segmentIndex;
	Real length;
	Real radius;
} IntersectionData;

class NodeData
{
public:

	NodeData(Real healthy_flow, Real damaged_flow, std::list<IntersectionData*>* intersectionDataList);
	NodeData();
	~NodeData();
	IntersectionData** GetInvolvedEdges() const;
	IntersectionData* GetInvolvedEdge(size_t index) const;
	size_t InvolvedEdgesSize() const;
	void SetInvolvedEdgesSize(size_t v);

	Real healthy_flow;
	Real damaged_flow;
	Real healthy_flow_area;
	Real damaged_flow_area;

	Real average_healthy_flow;
	Real average_damaged_flow;

	Real max_healthy_flow;
	Real max_damaged_flow;

	Real radius_change;

	unsigned int inflow_edges_count;

	Real area_diff() const;
	Real max_flow_change() const;
	Real avg_flow_change() const;
	Real flow_change() const;


private:
	IntersectionData** involvedEdges;
	size_t involvedEdgesSize;

};



#endif
