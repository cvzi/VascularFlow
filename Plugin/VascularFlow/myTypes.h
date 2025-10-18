#ifndef MYTYPES_H
#define MYTYPES_H

#include <ostream>

// Switch numeric precision by defining USE_DOUBLE_PRECISION:
//   (undefined)              -> uses float (default)
//   -DUSE_DOUBLE_PRECISION   -> uses double
#if defined(USE_DOUBLE_PRECISION)
using Real = double;
#else
using Real = float;
#endif

// VTK array type alias for Real
#if defined(USE_DOUBLE_PRECISION)
#include <vtkDoubleArray.h>
using VtkRealArray = vtkDoubleArray;
#else
#include <vtkFloatArray.h>
using VtkRealArray = vtkFloatArray;
#endif

// Decide reading precision for HDF5 files
#if defined(USE_DOUBLE_PRECISION)
#define HDF5_REAL_TYPE H5T_NATIVE_DOUBLE
#else
#define HDF5_REAL_TYPE H5T_NATIVE_FLOAT
#endif


#include <sstream>
#include <string>
#include <iostream>
#include <list>
#include <tuple>
#include <unordered_map>
#include <string>
#include <iterator>

#include <boost/shared_ptr.hpp>
#include <boost/functional/hash.hpp>
#include <boost/iterator/function_output_iterator.hpp>
#include <boost/optional/optional_io.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/algorithm/string.hpp>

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

#include "NodeData.h"
#include "NodeMinMax.h"


// Macros

#define volume_bbox(bbox)     (bbox.xmax() - bbox.xmin()) * (bbox.ymax() - bbox.ymin()) * (bbox.zmax() - bbox.zmin())
#define segment_length_p(s)     sqrt((s)->squared_length())


// Useful typedefs
typedef CGAL::Simple_cartesian<Real> K;
typedef K::FT FT;
typedef K::Point_3 Point;
typedef K::Plane_3 Plane;
typedef K::Segment_3 Segment;
typedef K::Triangle_3 Triangle;
typedef CGAL::Box_intersection_d::Box_d<Real, 3, CGAL::Box_intersection_d::ID_NONE> Box;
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
	Real x, y, z;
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

const std::list<Segment*>* get_from_octree_cell(const MapNodeIdToSegmentList* m, Node const& node);


NodeAndNodeMinMax* get_cell_min_max_node(MapNodeIdToNodeNodeMinMax* m, Node const& node);



/*
* Creates a lambda function `[&](Node& node) -> bool` that returns true if the node
* has children in the selected interval or if the node is a leaf it is inside the selected interval
* The lambda function can be used by Min_max_iterator
*/
#define MIN_MAX_INTERVAL(node, selected_min, selected_max, member) [&](const Node& node) -> bool { \
NodeMinMax* minMax = Cache.get_cell_min_max(node).get(); \
if (minMax == nullptr) { \
	return false; \
} \
if (node.is_leaf()) { \
	return minMax-> member ## _min >= selected_min && minMax-> member ## _max <= selected_max; \
} \
else { \
	return minMax-> member ## _min >= selected_min || minMax-> member ## _max <= selected_max; \
} \
}

/*
* Same as above but selects nodes that are not in the interval
*/
#define INV_MIN_MAX_INTERVAL(node, selected_min, selected_max, member) [&](const Node& node) -> bool { \
NodeMinMax* minMax = Cache.get_cell_min_max(node).get(); \
if (minMax == nullptr) { \
	return false; \
} \
return minMax-> member ## _min < selected_min || minMax-> member ## _max > selected_max; \
}


/*
* Same as above but selected_min/selected_max are percent numbers from 0-100
*/
#define MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, member) [&](const Node& node) -> bool { \
NodeMinMax* minMax = Cache.get_cell_min_max(node).get(); \
if (minMax == nullptr) { \
	return false; \
} \
Real d = rootMinMax-> member ## _max - rootMinMax-> member ## _min; \
if (d == 0) { \
	return false; \
} \
Real p_min = ((minMax-> member ## _min - rootMinMax-> member ## _min) * 100) / d; \
Real p_max = ((minMax-> member ## _max - rootMinMax-> member ## _min) * 100) / d; \
if (node.is_leaf()) { \
	return p_min >= selected_min && p_max <= selected_max; \
} \
else { \
	return p_min >= selected_min || p_max <= selected_max; \
} \
}

/*
* Same as above but selects nodes that are not in the interval
*/
#define INV_MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, member) [&](const Node& node) -> bool { \
NodeMinMax* minMax = Cache.get_cell_min_max(node).get(); \
if (minMax == nullptr) { \
	return false; \
} \
Real d = rootMinMax-> member ## _max - rootMinMax-> member ## _min; \
if (d == 0) { \
	return false; \
} \
Real p_min = ((minMax-> member ## _min - rootMinMax-> member ## _min) * 100) / d; \
Real p_max = ((minMax-> member ## _max - rootMinMax-> member ## _min) * 100) / d; \
return p_min < selected_min || p_max > selected_max; \
}


#endif
