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

	NodeData(float healthy_flow, float damaged_flow, IntersectionData** involvedEdges, int involvedEdgesSize);
	NodeData();
	~NodeData();

	float healthy_flow;
	float damaged_flow;
	IntersectionData** involvedEdges;
	int involvedEdgesSize;

};



#endif
