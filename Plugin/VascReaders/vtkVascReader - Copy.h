// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef vtkVascReader_h
#define vtkVascReader_h
// Gives access to macros for communication with the UI
#include "vtkFiltersCoreModule.h"
#include "vtkUnstructuredGridAlgorithm.h"


#include <vtkSmartPointer.h>
#include <vtkCellArray.h>
#include <vtkGlyph3D.h>
#include <vtkHexahedron.h>
#include <vtkPolyLine.h>
#include <vtkPolyData.h>
#include <vtkNew.h>
#include <vtkFloatArray.h>
#include <vtkCellData.h>
#include <vtkPoints.h>


#include <CGAL/Simple_cartesian.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits.h>
#include <CGAL/AABB_segment_primitive.h>
#include <CGAL/Box_intersection_d/Box_d.h>
#include <CGAL/Box_intersection_d/Box_traits_d.h>
#include <CGAL/box_intersection_d.h>
#include <CGAL/Bbox_2.h>
#include <CGAL/Kernel_d/Iso_box_d.h>
#include <CGAL/Octree.h>
#include <CGAL/Point_set_3.h>
#include <CGAL/Point_set_3/IO.h>
#include <CGAL/Orthtree/Node.h>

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


class VascCache
{
public:

	VascCache();
	~VascCache();

	char* GetFileName();
	void SetFileName(char* fileName);
	char* GetBucketSize();
	void SetBucketSize(int bucketSize);

	std::vector<Segment>* GetSegments();


	Octree* VascCache::MakeOctree(char* file_name, int bucket_size, vtkUnstructuredGridAlgorithm* plugin);

	std::vector<Segment> segments;

	vtkNew<vtkCellArray> all_cells;
	vtkNew<vtkPoints> all_vtk_points;

	vtkNew<vtkFloatArray> healthy_flow_cell_array;
	vtkNew<vtkFloatArray> damaged_flow_cell_array;
	vtkNew<vtkFloatArray> changed_flow_cell_array;
	vtkNew<vtkIntArray> segment_count_cell_array;
	vtkNew<vtkIntArray> depth_cell_array;

private:
	int BucketSize;
	char* FileName;
	Octree* octree;


};


// Inherit from the desired filter
class vtkVascReader : public vtkUnstructuredGridAlgorithm
{
public:
	// VTK requirements
	static vtkVascReader* New();
	vtkTypeMacro(vtkVascReader, vtkUnstructuredGridAlgorithm);
	// Prints the values of the specific data
	void PrintSelf(ostream& os, vtkIndent indent) override;

	// Get/Set the name of the input file.
	vtkSetStringMacro(FileName);
	vtkGetStringMacro(FileName);

	// Communicate with the UI
	vtkSetMacro(BucketSize, int);
	vtkGetMacro(BucketSize, int);

	vtkSetMacro(Length, double);
	vtkGetMacro(Length, double);
	vtkSetMacro(LengthInfo, double);
	vtkGetMacro(LengthInfo, double);
	vtkSetMacro(MainIterations, int);
	vtkGetMacro(MainIterations, int);




	// Pipeline functions:
	// Performs the isotropic remeshing algorithm and fills the output object here.
	int RequestData(vtkInformation*, vtkInformationVector**, vtkInformationVector*)override;
	// Specifies the type of the output object.
	int FillOutputPortInformation(int, vtkInformation* info)override;

protected:
	vtkVascReader();
	virtual ~vtkVascReader() {}

	// Computes the bbox's diagonal length to set the default target edge length.
	int RequestInformation(vtkInformation*, vtkInformationVector**, vtkInformationVector*);
	// The input file's name.
	char* FileName;

private:
	// Data set by the UI and used by the algorithm
	int BucketSize;
	double Length;
	double LengthInfo;
	int MainIterations;
	VascCache* Cache;

// Not implemented
	vtkVascReader(const vtkVascReader&);
	void operator=(const vtkVascReader&);
};



#endif
