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

private:
	IntersectionData** involvedEdges;
	int involvedEdgesSize;

};



#endif
