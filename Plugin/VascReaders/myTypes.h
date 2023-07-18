#ifndef CGALTYPES_H
#define CGALTYPES_H

#include <CGAL/Simple_cartesian.h>
#include <CGAL/Box_intersection_d/Box_d.h>
#include <CGAL/Box_intersection_d/Box_traits_d.h>
#include <CGAL/box_intersection_d.h>
#include <CGAL/Octree.h>
#include <CGAL/Point_set_3.h>
#include <CGAL/Point_set_3/IO.h>
#include <CGAL/Orthtree/Node.h>
#include <CGAL/Orthtree/Traversal_iterator.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Boolean_set_operations_2.h>

#include <boost/shared_ptr.hpp>

#include <ostream>
#include <sstream>
#include <string>
#include <iostream>
#include <list>
#include <tuple>
#include <unordered_map>
#include <string>
#include <iterator>

#include <boost/functional/hash.hpp>
#include <boost/iterator/function_output_iterator.hpp>
#include <boost/optional/optional_io.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/algorithm/string.hpp>


#include "NodeData.h"
#include "NodeMinMax.h"


// Macros

#define volume_bbox(bbox)     (bbox.xmax() - bbox.xmin()) * (bbox.ymax() - bbox.ymin()) * (bbox.zmax() - bbox.zmin())
#define segment_length_p(s)     sqrt((s)->squared_length())


// Useful typedefs
typedef CGAL::Simple_cartesian<float> K;
typedef K::FT FT;
typedef K::Point_3 Point;
typedef K::Plane_3 Plane;
typedef K::Segment_3 Segment;
typedef K::Triangle_3 Triangle;
typedef CGAL::Box_intersection_d::Box_d<float, 3, CGAL::Box_intersection_d::ID_NONE> Box;
typedef K::Iso_cuboid_3 Iso_cuboid;
typedef CGAL::Point_set_3<Point> Point_set;
typedef Point_set::Point_map Point_map;
typedef CGAL::Bbox_3 Bbox;

typedef std::list<Segment>::iterator Iterator;
typedef CGAL::Octree<K, Point_set, Point_map> Octree;
typedef Octree::Node Node;
typedef Octree::Node::Global_coordinates Global_coordinates;
typedef Octree::Node::Local_coordinates Local_coordinates;
typedef Octree::Node::Adjacency Adjacency;
typedef boost::iterator_range<CGAL::Traversal_iterator<Node> > Node_range;


// For std-hashmap:

struct Vertex
{
	float x, y, z;
};

struct NodeId
{
	std::uint32_t x, y, z, d;
};

typedef struct NodeAndNodeMinMax {
	Node node;
	boost::shared_ptr<NodeMinMax> nodeMinMax;
} NodeAndNodeMinMax;

namespace std {
	template<> struct hash<::Vertex> : boost::hash<::Vertex> {};
	template<> struct hash<::Global_coordinates> : boost::hash<::Global_coordinates> {};
	template<> struct hash<::NodeId> : boost::hash<::NodeId> {};
}

using MapVertexToPoint = std::unordered_map<Vertex, Point>;
using MapNodeIdToSegmentList = std::unordered_map<NodeId, std::list<Segment*>>;
using MapNodeIdToNodeData = std::unordered_map<NodeId, boost::shared_ptr<NodeData>>;
using MapNodeIdToNodeMinMax = std::unordered_map<NodeId, boost::shared_ptr<NodeMinMax>>;
using MapNodeIdVisited = std::unordered_map<NodeId, bool>;
using MapNodeIdToNodeNodeMinMax = std::unordered_map<NodeId, NodeAndNodeMinMax>;



// Function prototypes:
auto as_tuple(Vertex const& v) -> decltype(auto);
auto as_tuple(Global_coordinates const& v) -> decltype(auto);
auto as_tuple(NodeId const& v) -> decltype(auto);
NodeId nodeId(Node const& n);
bool operator==(NodeId const& l, NodeId const& r);
std::size_t hash_value(NodeId const& n);
bool operator==(Vertex const& l, Vertex const& r);
std::size_t hash_value(Vertex const& v);
std::size_t hash_value(Global_coordinates const& v);
std::ostream& operator<<(std::ostream& os, NodeId ni);


Point create_point(MapVertexToPoint* m, Point_set* points, Vertex const& v);

void add_to_octree_cell(MapNodeIdToSegmentList* m, Node const& node, Segment* segment);

std::list<Segment*>* get_from_octree_cell(MapNodeIdToSegmentList* m, Node const& node);


NodeAndNodeMinMax* get_cell_min_max_node(MapNodeIdToNodeNodeMinMax* m, Node const& node);

#endif
