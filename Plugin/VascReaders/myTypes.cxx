
#include <myTypes.h>

auto as_tuple(Vertex const& v) -> decltype(auto) {
	return std::tie(v.x, v.y, v.z);
}

auto as_tuple(Global_coordinates const& v) -> decltype(auto) {
	return std::tie(v[0], v[1], v[2]);
}



auto as_tuple(NodeId const& v) -> decltype(auto) {
	return std::tie(v.x, v.y, v.z, v.d);
}


NodeId nodeId(Node const& n) {
	Global_coordinates v = n.global_coordinates();
	NodeId id = { v[0], v[1], v[2], n.depth() };
	return id;
}

bool operator==(NodeId const& l, NodeId const& r) {
	return l.x == r.x && l.y == r.y && l.z == r.z && l.d == r.d;
}
std::size_t hash_value(NodeId const& n)
{
	using boost::hash_value;
	return hash_value(as_tuple(n));
}


bool operator==(Vertex const& l, Vertex const& r)
{
	return l.x == r.x && l.y == r.y && l.z == r.z;
}




std::size_t hash_value(Vertex const& v)
{
	using boost::hash_value;
	return hash_value(as_tuple(v));
}
std::size_t hash_value(Global_coordinates const& v)
{
	using boost::hash_value;
	return hash_value(as_tuple(v));
}



std::ostream& operator<<(std::ostream& os, NodeId ni) {
	return os << "NodeId{(" << ni.x << " " << ni.y << " " << ni.z << ") (" << ni.d << ")}";
}




Point create_point(MapVertexToPoint* m, Point_set* points, Vertex const& v) {
	auto iter = m->find(v);
	if (iter == m->end()) {
		Point p(v.x, v.y, v.z);
		(*m)[v] = p;
		points->insert(p);
		return p;
	}
	else {
		return iter->second;
	}
}

void add_to_octree_cell(MapNodeIdToSegmentList* m, Node const& node, Segment* segment) {
	auto id = nodeId(node);
	auto iter = m->find(id);
	if (iter == m->end()) {
		auto seg_list = std::list<Segment*>();
		seg_list.push_back(segment);
		(*m)[id] = seg_list;
		return;
	}
	else {
		iter->second.push_back(segment);
	}
}


const std::list<Segment*>* get_from_octree_cell(const MapNodeIdToSegmentList* m, Node const& node) {
	auto iter = m->find(nodeId(node));
	if (iter == m->end()) {
		return nullptr;
	}
	else {
		return &(iter->second);
	}
}


NodeAndNodeMinMax* get_cell_min_max_node(MapNodeIdToNodeNodeMinMax* m, Node const& node) {
	auto iter = m->find(nodeId(node));
	if (iter == m->end()) {
		return nullptr;
	}
	else {
		return &iter->second;
	}
}