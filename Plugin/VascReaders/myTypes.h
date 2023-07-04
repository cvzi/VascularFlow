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

#include <NodeData.h>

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



struct Vertex
{
	float x, y, z;
};

struct NodeId
{
	std::uint32_t x, y, z, d;
};


namespace std {
	template<> struct hash<::Vertex> : boost::hash<::Vertex> {};
	template<> struct hash<::Global_coordinates> : boost::hash<::Global_coordinates> {};
	template<> struct hash<::NodeId> : boost::hash<::NodeId> {};
}

using MapVertexToPoint = std::unordered_map<Vertex, Point>;

//using MapNodeIdToSegmentList = std::unordered_map<Global_coordinates, std::list<Segment*>>;
using MapNodeIdToSegmentList = std::unordered_map<NodeId, std::list<Segment*>>;

using MapNodeIdToNodeData = std::unordered_map<NodeId, boost::shared_ptr<NodeData>>;

using MapNodeIdVisited = std::unordered_map<NodeId, bool>;



#endif
