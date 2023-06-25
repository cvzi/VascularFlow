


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
typedef CGAL::AABB_segment_primitive<K, Iterator> Primitive;
typedef CGAL::AABB_traits<K, Primitive> Traits;
typedef CGAL::AABB_tree<Traits> Tree;
typedef CGAL::Octree<K, Point_set, Point_map> Octree;
typedef Octree::Node Node;
typedef Octree::Node::Global_coordinates Global_coordinates;
typedef Octree::Node::Local_coordinates Local_coordinates;
typedef Octree::Node::Adjacency Adjacency;




struct Vertex
{
	float x, y, z;
};

struct NodeId
{
	std::uint32_t x, y, z, d;
};


NodeId nodeId(Node const&);

namespace std {
	template<> struct hash<::Vertex> : boost::hash<::Vertex> {};
	template<> struct hash<::Global_coordinates> : boost::hash<::Global_coordinates> {};
	template<> struct hash<::NodeId> : boost::hash<::NodeId> {};
}

using vertex_map = std::unordered_map<Vertex, Point>;

//using node_seg_map = std::unordered_map<Global_coordinates, std::list<Segment*>>;
using node_seg_map = std::unordered_map<NodeId, std::list<Segment*>>;

int main(int, char* []);
Node makeIntersectionsVtk(Node, bool, Octree*, node_seg_map*, vtkSmartPointer<vtkPolyData>, vtkSmartPointer<vtkUnstructuredGrid>);

