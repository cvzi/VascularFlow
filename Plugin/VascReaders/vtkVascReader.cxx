// SPDX-License-Identifier: GPL-3.0-or-later
#include <ostream>
#include <sstream>
#include <string>
#include <iostream>
#include <list>
#include <tuple>
#include <unordered_map>
#include <string>
#include <stack>
#include <math.h>
#include <iterator>
#include <filesystem>
#include <limits>
#include <algorithm>
#include <execution>

#include <boost/functional/hash.hpp>
#include <boost/iterator/function_output_iterator.hpp>
#include <boost/optional/optional_io.hpp>
#include <boost/math/constants/constants.hpp>

#include "vtkInformationVector.h"
#include "vtkCallbackCommand.h"
#include "vtkCommand.h"
#include "vtkDataArraySelection.h"
#include "vtkVascReader.h"
#include "vtkUnstructuredGrid.h"
#include "vtkInformation.h"
#include <vtkSmartPointer.h>
#include <vtkGlyph3D.h>
#include <vtkHexahedron.h>
#include <vtkPolyLine.h>
#include <vtkPolyData.h>
#include <vtkCellData.h>
#include <vtkLine.h>
#include "hdf5.h"


// Declare the plugin
vtkStandardNewMacro(vtkVascReader);


/*

TODO

Default bucket size is too small. If it is not set, it needs to be reasonable value calculated from the dataset size

Radius change logarithmic

Move reading part and octree part to functions

how to improve big cells? Add some fake points?

Add some fake points to the output to move the octree away from the origin

Extra unstructured grid as output

When rendering all edges, just iterate over the segments, don't use the octree

min max for all variables, also other way around 


*/


static const char GEOM_GROUP_GEOM_ARRAY_PATH[] = "/GEOM_GROUP/GEOM_ARRAY";



static const char array_name_healthy_flow[] = "sum(healthy_flow * vessel_volume) / cell_volume";
static const char array_name_damaged_flow[] = "sum(damaged_flow * vessel_volume) / cell_volume";
static const char array_name_flow_change[] = "Change: sum(flow * vessel_volume) / cell_volume";
static const char array_name_segment_count[] = "Number of intersected edges";
static const char array_name_octree_level[] = "Octree level";

static const char array_name_heathly_flow_area[] = "Healthy flow * cross_section_area";
static const char array_name_damaged_flow_area[] = "Damaged flow * cross_section_area";
static const char array_name_flow_area_diff[] = "Change: flow * cross_section_area";

static const char array_name_radius_change[] = "Radius Change";

static const char array_name_average_flow_change[] = "Change: Average Flow per cell";

static const char array_name_max_flow_change[] = "Change: Maximum Flow per cell";

static const char array_name_average_damaged_flow[] = "Average Damaged Flow";

static const char array_name_flowin_edges[] = "Number of intersected edges without child edges";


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

boost::shared_ptr<NodeData> get_from_octree_cell(MapNodeIdToNodeData* m, Node const& node) {
	auto iter = m->find(nodeId(node));
	if (iter == m->end()) {
		return nullptr;
	}
	else {
		return iter->second;
	}
}

std::list<Segment*>* get_from_octree_cell(MapNodeIdToSegmentList* m, Node const& node) {
	auto iter = m->find(nodeId(node));
	if (iter == m->end()) {
		return nullptr;
	}
	else {
		return &(iter->second);
	}
}



inline float length(const Segment* segment) {
	return sqrt(segment->squared_length());
}

inline float length(const Segment segment) {
	return sqrt(segment.squared_length());
}

inline float volume(CGAL::Bbox_3 bbox) {
	return (bbox.xmax() - bbox.xmin()) * (bbox.ymax() - bbox.ymin()) * (bbox.zmax() - bbox.zmin());
}


class My_Octree_iterator {
public:
	virtual Node next() = 0;
};


class Leaves_iterator : public My_Octree_iterator {

private:
	Octree* octree;
	Node_range node_range;
	CGAL::Traversal_iterator<Node> iter;
public:
	/*!
	  constructs a leaf traversal
	*/
	Leaves_iterator(Octree* octree) {

		this->octree = octree;

		node_range = octree->traverse<CGAL::Orthtrees::Leaves_traversal>();

		iter = node_range.begin();

	}

	Node next() {
		Node n = *iter;
		++iter;
		return n;
	}

};

class Full_Level_iterator : public My_Octree_iterator {

private:

	const std::size_t depth;
	std::stack<Node> todo;
public:
	/*!
	  constructs a same-depth/same-level traversal, 
	  return all nodes at the specified levels, if no node exists at the level, the next higher node is returned
	*/
	Full_Level_iterator(std::size_t depth, Node root) : depth(depth) {
		for (int i = 0; i < Node::Degree::value; ++i)
			todo.push(root[std::size_t(Node::Degree::value - 1 - i)]);
	}

	Node next() {
		while (!todo.empty())
		{
			Node node = todo.top();
			todo.pop();

			if (node.depth() == depth || node.is_leaf()) {
				return node;
			}

			if (!node.is_leaf())
				for (int i = 0; i < Node::Degree::value; ++i)
					todo.push(node[std::size_t(Node::Degree::value - 1 - i)]);
		}
		return Node();
	}
};



/*
 Traverse octree similar to Octree::traverse() but start from the specified node instead of from the root
*/
template<typename Traversal>
Node_range traverse_from(const Traversal& traversal, Node from) {

	Node first = traversal.first(from);

	std::function<Node(Node)> next
		= [&](const Node& n) -> Node { return traversal.next(n); };

	return boost::make_iterator_range(CGAL::Traversal_iterator<Node>(first, next),
		CGAL::Traversal_iterator<Node>());
}


float* vtkVascReader::read_healthy_flow(hid_t file) {
	hid_t dset = H5Dopen2(file, "/FLOW_GROUP/HEALTHY_FLOW_ARRAY", H5P_DEFAULT);

	if (dset < 0) {
		dset = H5Dopen2(file, "/FLOW_GROUP/HEALTHY_CONDUCTANCE_ARRAY", H5P_DEFAULT);
	}

	hsize_t dims[10];
	hid_t space = H5Dget_space(dset);
	int ndims = H5Sget_simple_extent_dims(space, dims, NULL);

	vtkWarningWithObjectMacro(this, << "hdf5 matrix dims HEALTHY_FLOW_ARRAY: " << ndims);

	hsize_t rows = dims[0];


	float* arr;
	arr = (float*)malloc(sizeof(float) * rows);

	vtkWarningWithObjectMacro(this, << "Read /FLOW_GROUP/HEALTHY_FLOW_ARRAY....");
	H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, space, H5P_DEFAULT, arr);

	H5Sclose(space);
	H5Dclose(dset);
	return arr;
}
float* vtkVascReader::read_damaged_flow(hid_t file) {
	hid_t dset = H5Dopen2(file, "/FLOW_GROUP/DAMAGED_FLOW_ARRAY", H5P_DEFAULT);

	if (dset < 0) {
		dset = H5Dopen2(file, "/FLOW_GROUP/DAMAGED_CONDUCTANCE_ARRAY", H5P_DEFAULT);
	}

	if (dset < 0) {
		return nullptr;
	}

	hsize_t dims[10];
	hid_t space = H5Dget_space(dset);
	int ndims = H5Sget_simple_extent_dims(space, dims, NULL);

	vtkWarningWithObjectMacro(this, << "hdf5 matrix dims DAMAGED_FLOW_ARRAY: " << ndims);

	hsize_t rows = dims[0];

	float* arr;
	arr = (float*)malloc(sizeof(float) * rows);

	vtkWarningWithObjectMacro(this, << "Read /FLOW_GROUP/DAMAGED_FLOW_ARRAY....");
	H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, space, H5P_DEFAULT, arr);

	H5Sclose(space);
	H5Dclose(dset);
	return arr;
}

float* vtkVascReader::read_damaged_radii(hid_t file) {
	hid_t dset = H5Dopen2(file, "/DAMAGE_GROUP/DAMAGED_RADII_ARRAY", H5P_DEFAULT);

	if (dset < 0) {
		return nullptr;
	}

	hsize_t dims[10];
	hid_t space = H5Dget_space(dset);
	int ndims = H5Sget_simple_extent_dims(space, dims, NULL);

	vtkWarningWithObjectMacro(this, << "hdf5 matrix dims DAMAGED_RADII_ARRAY: " << ndims);

	hsize_t rows = dims[0];

	float* arr;
	arr = (float*)malloc(sizeof(float) * rows);

	vtkWarningWithObjectMacro(this, << "Read /DAMAGE_GROUP/DAMAGED_RADII_ARRAY....");
	H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, space, H5P_DEFAULT, arr);

	H5Sclose(space);
	H5Dclose(dset);
	return arr;
}




int index_of(std::vector<Segment>* vct, Segment* element) {
	auto itr = std::find(vct->begin(), vct->end(), *element);
	if (itr == vct->end())
		return -1;
	return std::distance(vct->begin(), itr);
}


void vtkVascReader::SelectionModifiedCallback(
	vtkObject* obj, unsigned long i, void* clientdata, void*)
{
	// TODO notify array selection changed

	auto self = static_cast<vtkVascReader*>(clientdata);

	//vtkWarningWithObjectMacro(obj, << "vtkVascReader::SelectionModifiedCallback(," << i << ",,)");
}


std::mutex vtkVascReader::node_data_map_mutex;

// -----------------------------------------------------------------------------
// Constructor
// Fills the number of input and output objects.
// Initializes the members that need it.
vtkVascReader::vtkVascReader() : Cache()
{
	FileName = nullptr;
	SetNumberOfInputPorts(0);
	SetNumberOfOutputPorts(1);

	// Setup the selection callback to modify this object when an array
	// selection is changed.
	this->SelectionObserver->SetCallback(&vtkVascReader::SelectionModifiedCallback);
	this->SelectionObserver->SetClientData(this);
	this->PointDataArraySelection->AddObserver(vtkCommand::ModifiedEvent, this->SelectionObserver);
}

// -----------------------------------------------------------------------------
// Destructor
// Deletes the cache
vtkVascReader::~vtkVascReader()
{

	this->PointDataArraySelection->RemoveObserver(this->SelectionObserver);
	Cache.ResetFileCompletely();
}


// ----------------------------------------------------------------------------
// Gets the input
// Creates CGAL::Surface_mesh from vtkPolydata
// Calls the CGAL::isotropic_remeshing algorithm
// Fills the output vtkPolyData from the result.
int vtkVascReader::RequestData(vtkInformation* vtkNotUsed(request),
	vtkInformationVector** vtkNotUsed(inputVector),
	vtkInformationVector* outputVector)
{
	vtkWarningWithObjectMacro(this, << "vtkVascReader::RequestData()");

	std::unordered_map<size_t, bool> segments_displayed;

	double* scalar_range = GetScalarRange();
	bool scalar_filter_enabled = GetScalarFilterEnabled() > 0;

	if (scalar_filter_enabled) vtkWarningWithObjectMacro(this, << "ScalarRange: " << scalar_range[0] << " - " << scalar_range[1]);


	int maxOctreeLevelsToDisplay = GetMaxOctreeLevelsToDisplay();
	maxOctreeLevelsToDisplay = maxOctreeLevelsToDisplay < 0 ? 0 : maxOctreeLevelsToDisplay;

	char* filename = GetFileName();

	int bucketSize = GetBucketSize();
	bucketSize = bucketSize > 0 ? bucketSize : 1;

	vtkWarningWithObjectMacro(this, << "Cache.SetFileName( " << filename << " )");
	Cache.SetFileName(filename);

	vtkWarningWithObjectMacro(this, << "Cache.SetBucketSize( " << bucketSize << " )");
	Cache.SetBucketSize(bucketSize);

	int showEdgesUntilLevel = GetShowEdgesLevel();
	bool showEdges = GetShowEdgesEnabled() > 0 && showEdgesUntilLevel > 0;
	vtkWarningWithObjectMacro(this, << "Show edges: " << (showEdges ? "yes " : "no ") << (showEdges ? GetShowEdgesLevel() : 0));

	hid_t file = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);

	vtkWarningWithObjectMacro(this, << "Cache.ShouldReloadOctree()): " << (Cache.ShouldReloadOctree() ? "true" : "false"));
	if (Cache.ShouldReloadOctree()) {

		hid_t dset = H5Dopen2(file, GEOM_GROUP_GEOM_ARRAY_PATH, H5P_DEFAULT);


		hsize_t dims[10];
		hid_t space = H5Dget_space(dset);
		int ndims = H5Sget_simple_extent_dims(space, dims, NULL);

		vtkWarningWithObjectMacro(this, << GEOM_GROUP_GEOM_ARRAY_PATH << " matrix dims: " << ndims);

		hsize_t rows = dims[0];
		hsize_t cols = dims[1];
		Cache.rows = rows;


		vtkWarningWithObjectMacro(this, << "Read " << GEOM_GROUP_GEOM_ARRAY_PATH << "....");
		//H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, space, H5P_DEFAULT, matrix);

		// Point set will be used to hold our points
		Cache.points.reserve(rows / 2 > 5000000 ? 5000000 : rows / 2);

		auto m = MapVertexToPoint();
		m.reserve(rows / 2 > 5000000 ? 5000000 : rows / 2);

		float x0, y0, z0, x1, y1, z1;
		Point p0, p1;
		Vertex v;

		hsize_t row_chunk_size = 7000000;
		hsize_t row_chunk_count = ceil((float)rows / row_chunk_size);
		hsize_t offset[2] = { 0 ,0 };
		hsize_t count[2] = { rows, cols };
		hsize_t filespace = H5Dget_space(dset);
		hsize_t bufferspace = H5Screate_simple(2, count, NULL);
		hsize_t buffer_start[2] = { 0,0 };
		float* buffer = (float*)malloc(sizeof(float) * row_chunk_size * cols);

		if (!Cache.radius) {
			Cache.radius = (float*)malloc(sizeof(float) * rows);
		}

		vtkWarningWithObjectMacro(this, << "Create Segments from points.... ");

		SetProgressText("Create Segments from points");
		UpdateProgress(0.0);

		hsize_t j = 0;
		for (hsize_t row_chunk_index = 0; row_chunk_index < row_chunk_count; ++row_chunk_index) {
			count[0] = row_chunk_index == row_chunk_count - 1 ? rows - (row_chunk_index * row_chunk_size) : row_chunk_size;
			offset[0] = row_chunk_index * row_chunk_size;
			vtkWarningWithObjectMacro(this, << "Reading rows " << offset[0] << " - " << (offset[0] + count[0]) << " " << ((((float)offset[0] / rows) * 100.0)) << "% ..");
			H5Sselect_hyperslab(filespace, H5S_SELECT_SET, offset, NULL, count, NULL);
			H5Sselect_hyperslab(bufferspace, H5S_SELECT_SET, buffer_start, NULL, count, NULL);
			H5Dread(dset, H5T_NATIVE_FLOAT, bufferspace, filespace, H5P_DEFAULT, buffer);
			for (hsize_t i = 0; i < count[0]; i++) {
				x0 = buffer[cols * i];
				y0 = buffer[cols * i + 1];
				z0 = buffer[cols * i + 2];
				x1 = buffer[cols * i + 3];
				y1 = buffer[cols * i + 4];
				z1 = buffer[cols * i + 5];
				Cache.radius[j++] = buffer[cols * i + 6];

				v = { x0, y0, z0 };
				p0 = create_point(&m, &Cache.points, v);
				v = { x1, y1, z1 };
				p1 = create_point(&m, &Cache.points, v);
				Cache.segments.push_back(Segment(p0, p1));
			}

			if (m.size() > 500000) {
				vtkWarningWithObjectMacro(this, << "Clearing points map");
				m.clear();
				m.reserve(500000);
			}


			// insert a fake point to move the octree into one direction
			//Cache.points.insert(Point(1.0, 0.6, 0.6));

			// update progress bar
			this->UpdateProgress(static_cast<double>(offset[0]) / static_cast<double>(rows));
			if (this->GetAbortExecute())
			{
				return 0;
			}


		}
		



		vtkWarningWithObjectMacro(this, << "Reading geometry finished!");

		vtkWarningWithObjectMacro(this, << "Found " << Cache.points.number_of_points() << " points");

		vtkWarningWithObjectMacro(this, << "Found " << Cache.segments.size() << " edges");

		m.clear();

		free(buffer);
		H5Dclose(dset);
		H5Sclose(space);
		H5Sclose(bufferspace);
		H5Sclose(filespace);

		// Create an octree from the points
		UpdateProgress(0.0);
		SetProgressText("Create octree");
		Cache.octree = new Octree(Cache.points, Cache.points.point_map());
		vtkWarningWithObjectMacro(this, << "Octree created!");
	}

	vtkWarningWithObjectMacro(this, << "Cache.ShouldReloadCells(): " << (Cache.ShouldReloadCells() ? "true" : "false"));
	if (Cache.ShouldReloadCells()) {


		vtkWarningWithObjectMacro(this, << "Octree depth:" << Cache.octree->depth());
		SetProgressText(("Refine octree to bucket size " + std::to_string(bucketSize)).c_str());
		UpdateProgress(0.0);
		// Build the octree with a specific bucket size
		Cache.octree->refine(CGAL::Orthtrees::Maximum_number_of_inliers(bucketSize));
		vtkWarningWithObjectMacro(this, << "Octree refined!");

		// Add edges into octree
		SetProgressText("Sort edges into octree");
		UpdateProgress(0.1);
		vtkWarningWithObjectMacro(this, << "Sort edges into octree");
		auto octree_segments = MapNodeIdToSegmentList();

		float seg_bbox_xmin, seg_bbox_xmax, seg_bbox_ymin, seg_bbox_ymax, seg_bbox_zmin, seg_bbox_zmax;
		Bbox seg_bbox, node_bbox;



		int i = 0;
		for (auto iter = Cache.segments.begin(); iter != Cache.segments.end(); ++iter) {
			seg_bbox = iter->bbox();
			seg_bbox_xmin = seg_bbox.xmin();
			seg_bbox_xmax = seg_bbox.xmax();
			seg_bbox_ymin = seg_bbox.ymin();
			seg_bbox_ymax = seg_bbox.ymax();
			seg_bbox_zmin = seg_bbox.zmin();
			seg_bbox_zmax = seg_bbox.zmax();

			Node node = Cache.octree->locate(iter->point(0)); // start with node
			node_bbox = Cache.octree->bbox(node);

			// Check if the segment is inside the bbox
			while (seg_bbox_xmin < node_bbox.xmin() || seg_bbox_xmax > node_bbox.xmax() ||
				seg_bbox_ymin < node_bbox.ymin() || seg_bbox_ymax > node_bbox.ymax() ||
				seg_bbox_zmin < node_bbox.zmin() || seg_bbox_zmax > node_bbox.zmax()) {
				// it's not -> go one level up
				node = node.parent();
				node_bbox = Cache.octree->bbox(node);
			}
			add_to_octree_cell(&octree_segments, node, &(*iter));


			if (!(++i % 100000)) {
				this->UpdateProgress(static_cast<double>(i) / static_cast<double>(Cache.segments.size()));
				if (this->GetAbortExecute())
				{
					return 0;
				}
			}

		}

		int max = 0;

		/*
		for (auto iter = octree_segments.begin(); iter != octree_segments.end(); ++iter) {
			max = max > iter->second.size() ? max : iter->second.size();
			//if (iter->second.size() > 1000) {
			//	vtkWarningWithObjectMacro(this, << "Node: " << (iter->first)[0] << "," << (iter->first)[1] << "," << (iter->first)[2]);
			//}
		}
		vtkWarningWithObjectMacro(this, << "Max number of segments per cell: " << max);
		vtkWarningWithObjectMacro(this, << "Number of segments in root:      " << octree_segments[nodeId(octree.root())].size());
		*/

		UpdateProgress(0.0);

		SetProgressText("Read flow values");
		vtkWarningWithObjectMacro(this, << "Read flow values from hdf5:");
		if (!Cache.flow_healthy) {
			Cache.flow_healthy = read_healthy_flow(file);
		}

		vtkWarningWithObjectMacro(this, << "Read damaged flow values from hdf5:");
		SetProgressText("Read damaged flow values");
		if (!Cache.flow_damaged) {
			Cache.flow_damaged = read_damaged_flow(file);
		}

		if (Cache.flow_damaged == nullptr) {
			vtkWarningWithObjectMacro(this, << "!!! This file has no damaged flow, using healthy flow.");
			Cache.flow_damaged = (float*)malloc(sizeof(float) * Cache.rows);
			memcpy(Cache.flow_healthy, Cache.flow_damaged, sizeof(float)* Cache.rows);
		}

		if (!Cache.radii_damaged) {
			Cache.radii_damaged = read_damaged_radii(file);
		}

		if (Cache.radii_damaged == nullptr) {
			vtkWarningWithObjectMacro(this, << "!!! This file has no damaged radii, using healthy radii");
			Cache.radii_damaged = (float*)malloc(sizeof(float) * Cache.rows);
			memcpy(Cache.radius, Cache.radii_damaged, sizeof(float)* Cache.rows);
		}


		H5Fclose(file);

		SetProgressText("Create hash map for flow values");
		vtkWarningWithObjectMacro(this, << "Create hash map for flow values");
		std::unordered_map<Segment*, size_t> segment_index_map;
		size_t index = 0;
		for (auto iter = Cache.segments.begin(); iter != Cache.segments.end(); ++iter) {
			segment_index_map[&(*iter)] = index++;
		}

		// Traverse octree using Leaves_traversal


		vtkWarningWithObjectMacro(this, << "Count octree leaves...");
		SetProgressText("Traverse octree leaves and calculate intersections...");

		
		if (Cache.number_of_leaves < 0) {
			int leaf_counter = 0;
			for (Octree::Node leaf : Cache.octree->traverse<CGAL::Orthtrees::Leaves_traversal>()) {
				++leaf_counter;
			}
			Cache.number_of_leaves = leaf_counter;
		}


		vtkWarningWithObjectMacro(this, << "#Leaves: " << Cache.number_of_leaves);

		SetProgressText(("Traverse octree leaves and calculate intersections... " + std::to_string(Cache.number_of_leaves)).c_str());
		UpdateProgress(0.0);

		//auto intersectionDataList = std::list<IntersectionData*>();
		int leaf_counter = 0;
		vtkWarningWithObjectMacro(this, << "octree->traverse<CGAL::Orthtrees::Leaves_traversal>()");

		/*
		This loop traverses all the leaves of the octree and calculates the intersections for each leaf.
		It is parallelized using std::execution::par_unseq. Most of the loop only reads from std-containers
		which can be done without locking the threads. The last line of the loop is locked with a mutex to
		store the results in a std-container (it map an octree cell to a NodeData object).
		For an sequential execution, std::execution::par_unse can be replaced with std::execution::seq.
		*/
		auto tr = Cache.octree->traverse<CGAL::Orthtrees::Leaves_traversal>();
		std::for_each(std::execution::par_unseq, tr.begin(), tr.end(), [&](Octree::Node& leaf) -> int {
			if (!(leaf_counter % 100)) {
				vtkWarningWithObjectMacro(this, << "Calculate intersections " << (100.0 * static_cast<double>(leaf_counter) / static_cast<double>(Cache.number_of_leaves)) << " %");
				this->UpdateProgress(static_cast<double>(leaf_counter) / static_cast<double>(Cache.number_of_leaves));
				if (this->GetAbortExecute())
				{
					return 0;// TODO this only returns the lambda of the for_each, it doesn't stop the loop. Throw exception instead?
				}
			}

			// Calculate intersection of the edges (Segments) with the cell
			float sum = 0.0;
			int segment_counter = 0;
			float total_healthy_flow = 0.0;
			float total_damaged_flow = 0.0;
			float total_healthy_flow_area = 0.0;
			float total_damaged_flow_area = 0.0;
			float radius_healthy_total = 0.0;
			float radius_damaged_total = 0.0;

			float sum_raw_healthy_flow = 0.0;
			float sum_raw_damaged_flow = 0.0;

			float max_healthy_flow = 0.0;
			float max_damaged_flow = 0.0;

			float flow_healthy = 0.0;
			float flow_damaged = 0.0;

			std::list<std::list<Segment*>*> interesting_segments = std::list<std::list<Segment*>*>();
			std::list<IntersectionData*> intersectionDataList = std::list<IntersectionData*>();

			float r, r_damaged, len, segment_area_healthy, segment_area_damaged;
			float contained_length;
			size_t segment_index;

			int flowin_segment_counter = 0;

			CGAL::Bbox_3 bbox = Cache.octree->bbox(leaf);

			// Edges that are fully contained in the cell
			std::list<Segment*>* contained_segments = get_from_octree_cell(&octree_segments, leaf);
			if (contained_segments) {
				for (auto segment = contained_segments->begin(); segment != contained_segments->end(); ++segment) {
					segment_index = segment_index_map[*segment];
					r = Cache.radius[segment_index];
					r_damaged = Cache.radii_damaged[segment_index];
					radius_healthy_total += r;
					radius_damaged_total += r_damaged;

					flow_healthy = Cache.flow_healthy[segment_index];
					flow_damaged = Cache.flow_damaged[segment_index];


					len = length(*segment);
					//segment_area_healthy = boost::math::constants::pi<float>() * r * r;
					//segment_area_damaged = boost::math::constants::pi<float>() * r_damaged * r_damaged;
					//total_healthy_flow += len * segment_area_healthy * flow_healthy;
					//total_damaged_flow += len * segment_area_damaged  * flow_damaged;

					sum_raw_healthy_flow += flow_healthy;
					sum_raw_damaged_flow += flow_damaged;

					//max_healthy_flow = std::max(max_healthy_flow, flow_healthy);
					//max_damaged_flow = std::max(max_damaged_flow, flow_damaged);

					intersectionDataList.push_back(new IntersectionData{ segment_index, len, r });

					segment_counter++;
				}
			}

			// Get all the edges potentially intersecting the cell from higher levels of the octree
			interesting_segments.clear();
			Node parent = leaf.parent();
			while (!parent.is_null()) {
				auto new_segment_list = get_from_octree_cell(&octree_segments, parent);
				if (new_segment_list) {
					interesting_segments.push_back(new_segment_list);
				}
				parent = parent.parent();
			}


			// Check which edges from higher levels actually intersect with this cell
			for (auto interesting_segments_iter = interesting_segments.begin(); interesting_segments_iter != interesting_segments.end(); ++interesting_segments_iter) {
				for (auto segment = (*interesting_segments_iter)->begin(); segment != (*interesting_segments_iter)->end(); ++segment) {
					// Calculate intersection of the segment with the cell

					auto intersection = CGAL::intersection(**segment, bbox);
					if (intersection) {
						segment_index = segment_index_map[*segment];
						r = Cache.radius[segment_index];
						r_damaged = Cache.radii_damaged[segment_index];
						flow_healthy = Cache.flow_healthy[segment_index];
						flow_damaged = Cache.flow_damaged[segment_index];

						if (const Segment* partial_segment = boost::get<Segment>(&*intersection)) {
							segment_counter++;
							contained_length = length(partial_segment);

							// TODO Sum_segments[segment_volume  * segment_flow] / (cell_volume) = volume/time
							// TODO Sum_segments[PI*radius^2*partial_length  * flow] / (cell_volume)

							intersectionDataList.push_back(new IntersectionData{ segment_index, contained_length, r });

							/*
							auto segment_point_0 = (*segment)->point(0);
							auto contained_segment_point_0 = partial_segment->point(0);

							if (contained_segment_point_0 != segment_point_0) {
								total_healthy_flow_area += Cache.flow_healthy[segment_index] * segment_area_healthy;
								total_damaged_flow_area += Cache.flow_damaged[segment_index] * segment_area;
							}
							*/


							CGAL::Point_3 segment_point_0 = (*segment)->point(0);
							CGAL::Point_3 contained_segment_point_0 = partial_segment->point(0);

							if (contained_segment_point_0 != segment_point_0) {
								// Edge starts outside of cell and flows into cell
								flowin_segment_counter++;

								sum_raw_healthy_flow += flow_healthy;
								sum_raw_damaged_flow += flow_damaged;

								radius_healthy_total += r;
								radius_damaged_total += r_damaged;

								segment_area_healthy = boost::math::constants::pi<float>() * r * r;
								segment_area_damaged = boost::math::constants::pi<float>() * r_damaged * r_damaged;

								total_healthy_flow_area += flow_healthy * segment_area_healthy;
								total_damaged_flow_area += flow_damaged * segment_area_damaged;

								total_healthy_flow += flow_healthy * segment_area_healthy * contained_length;
								total_damaged_flow += flow_damaged * segment_area_damaged * contained_length;

								max_healthy_flow = std::max(max_healthy_flow, flow_healthy);
								max_damaged_flow = std::max(max_damaged_flow, flow_damaged);
							}

						}
						else {

							const Point* p = boost::get<Point>(&*intersection);
							/*
							vtkWarningWithObjectMacro(this, << "Intersection Point:");
							vtkWarningWithObjectMacro(this, << *p);
							vtkWarningWithObjectMacro(this, << leaf);
							*/

							CGAL::Point_3 segment_point_1 = (*segment)->point(1);

							if (*p == segment_point_1) {
								// Edges ends at the edge of the cell boundary and flows in

								flowin_segment_counter++;

								sum_raw_healthy_flow += flow_healthy;
								sum_raw_damaged_flow += Cache.flow_damaged[segment_index];

								segment_area_healthy = boost::math::constants::pi<float>() * r * r;
								segment_area_damaged = boost::math::constants::pi<float>() * r_damaged * r_damaged;

								total_healthy_flow_area += flow_healthy * segment_area_healthy;
								total_damaged_flow_area += flow_damaged * segment_area_damaged;

								max_healthy_flow = std::max(max_healthy_flow, flow_healthy);
								max_damaged_flow = std::max(max_damaged_flow, flow_damaged);

							}

						}

					}
				}

			}

			if (segment_counter == 0) {
				// skip empty cells
				//continue;
				return 0;
			}

			if (contained_segments && flowin_segment_counter == 0) {
				// All edges are in the cell and none intersect the cell boundary. This happens because of floating point errors.
				// (It's also the case for the very first edge)
				float max_length = -1;
				Segment* max_segment = nullptr;
				// assume that the longest edge is the one that flows into the cell
				for (auto segment = contained_segments->begin(); segment != contained_segments->end(); ++segment) {
					len = length(*segment);
					if (len > max_length) {
						max_length = len;
						max_segment = *segment;
					}

				}

				flowin_segment_counter++;

				contained_length = length(max_segment);

				segment_index = segment_index_map[max_segment];

				r = Cache.radius[segment_index];
				r_damaged = Cache.radii_damaged[segment_index];


				flow_healthy = Cache.flow_healthy[segment_index];
				flow_damaged = Cache.flow_damaged[segment_index];

				sum_raw_healthy_flow += flow_healthy;
				sum_raw_damaged_flow += flow_damaged;

				segment_area_healthy = boost::math::constants::pi<float>() * r * r;
				segment_area_damaged = boost::math::constants::pi<float>() * r_damaged * r_damaged;

				total_healthy_flow_area += flow_healthy * segment_area_healthy;
				total_damaged_flow_area += flow_damaged * segment_area_damaged;

				total_healthy_flow += flow_healthy * segment_area_healthy * contained_length;
				total_damaged_flow += flow_damaged * segment_area_damaged * contained_length;

				max_healthy_flow = std::max(max_healthy_flow, flow_healthy);
				max_damaged_flow = std::max(max_damaged_flow, flow_damaged);

			}


			float cell_volume = volume(bbox);
			float cell_healthy_flow = segment_counter > 0 ? total_healthy_flow / cell_volume : 0;
			float cell_damaged_flow = segment_counter > 0 ? total_damaged_flow / cell_volume : 0;
			boost::shared_ptr<NodeData> nodeData(new NodeData(cell_healthy_flow, cell_damaged_flow, &intersectionDataList));
			nodeData->healthy_flow_area = total_healthy_flow_area;
			nodeData->damaged_flow_area = total_damaged_flow_area;

			nodeData->radius_change = (radius_damaged_total + radius_healthy_total) > 0 ? 2 * (radius_damaged_total - radius_healthy_total) / (radius_damaged_total + radius_healthy_total) : 0;

			nodeData->average_healthy_flow = segment_counter > 0 ? sum_raw_healthy_flow / segment_counter : 0;
			nodeData->average_damaged_flow = segment_counter > 0 ? sum_raw_damaged_flow / segment_counter : 0;

			nodeData->max_healthy_flow = max_healthy_flow;
			nodeData->max_damaged_flow = max_damaged_flow;

			nodeData->inflow_edges_count = flowin_segment_counter;

			std::lock_guard<std::mutex> guard(node_data_map_mutex);
			Cache.node_data_map.emplace(nodeId(leaf), nodeData);
			leaf_counter++;
		});


		vtkWarningWithObjectMacro(this, << "Intersections calculated! ");


		//intersectionDataList.clear();
	}
	Cache.SetCacheFilled();

	// Generate unstructrured grid with octree-cell-hexahedrons and cell data
	vtkWarningWithObjectMacro(this, << "Generate cell data");
	UpdateProgress(0.0);

	vtkNew<vtkCellArray> all_cells;
	vtkNew<vtkPoints> all_vtk_points;
	vtkNew<vtkFloatArray> healthy_flow_cell_array;
	vtkNew<vtkFloatArray> damaged_flow_cell_array;
	vtkNew<vtkFloatArray> changed_flow_cell_array;
	vtkNew<vtkIntArray> segment_count_cell_array;
	vtkNew<vtkIntArray> depth_cell_array;

	vtkNew<vtkFloatArray> healthy_flow_area_array;
	vtkNew<vtkFloatArray> damaged_flow_area_array;
	vtkNew<vtkFloatArray> flow_area_diff_array;

	vtkNew<vtkFloatArray> radius_change_array;
	
	vtkNew<vtkFloatArray> average_flow_change_array;

	vtkNew<vtkFloatArray> max_flow_change_array;

	vtkNew<vtkFloatArray> average_damaged_flow_array;

	vtkNew<vtkIntArray> flowin_edges_count_array;



	healthy_flow_cell_array->SetName(array_name_healthy_flow);
	damaged_flow_cell_array->SetName(array_name_damaged_flow);
	changed_flow_cell_array->SetName(array_name_flow_change);
	segment_count_cell_array->SetName(array_name_segment_count);
	depth_cell_array->SetName(array_name_octree_level);

	healthy_flow_area_array->SetName(array_name_heathly_flow_area);
	damaged_flow_area_array->SetName(array_name_damaged_flow_area);
	flow_area_diff_array->SetName(array_name_flow_area_diff);

	radius_change_array->SetName(array_name_radius_change);

	average_flow_change_array->SetName(array_name_average_flow_change);

	max_flow_change_array->SetName(array_name_max_flow_change);

	average_damaged_flow_array->SetName(array_name_average_damaged_flow);

	flowin_edges_count_array->SetName(array_name_flowin_edges);


	float box_x0, box_y0, box_z0, box_x1, box_y1, box_z1;
	float cell_volume, cell_changed_flow;
	CGAL::Bbox_3 bbox;
	std::vector<std::array<float, 3>> pointCoordinates;

	int leaf_counter = 0;

	My_Octree_iterator* iterator = nullptr;

	if (maxOctreeLevelsToDisplay > 0) {
		iterator = new Full_Level_iterator(maxOctreeLevelsToDisplay, Cache.octree->root());
	}
	else {
		iterator = new Leaves_iterator(Cache.octree);
	}

	//for (Octree::Node node : Cache.octree->traverse<CGAL::Orthtrees::Leaves_traversal>()) {
	for (Node node = iterator->next(); !node.is_null(); node = iterator->next()) {
		leaf_counter++;
		//vtkErrorWithObjectMacro(this, << "Leaf: " << node);

		NodeData* nodeData;
		bool deleteNodeData = false;
		if (!node.is_leaf()) {
			// Accumulate data from children leaves
			deleteNodeData = true;
			nodeData = new NodeData();

			float damaged_flow_sum = 0.0;
			float healthy_flow_sum = 0.0;
			int node_counter = 0;
			int seg_counter = 0;
			for (Octree::Node subNode : traverse_from(CGAL::Orthtrees::Leaves_traversal(), node)) {
				NodeData* subNodeData = get_from_octree_cell(&Cache.node_data_map, subNode).get();
				if (!subNodeData) {
					continue;
				}
				healthy_flow_sum += subNodeData->healthy_flow;
				damaged_flow_sum += subNodeData->damaged_flow;
				seg_counter += subNodeData->InvolvedEdgesSize();
				node_counter++;
			}
			nodeData->healthy_flow = node_counter > 0 ? healthy_flow_sum / node_counter : 0;
			nodeData->damaged_flow = node_counter > 0 ? damaged_flow_sum / node_counter : 0;
			nodeData->SetInvolvedEdgesSize(node_counter > 0 ? seg_counter / node_counter : 0);
		}
		else {
			nodeData = get_from_octree_cell(&Cache.node_data_map, node).get();
		}


		if (!nodeData) {
			if (!node.is_leaf())
				vtkErrorWithObjectMacro(this, << "No node data: " << node);
			continue;
		}

		if (nodeData->InvolvedEdgesSize() == 0) {
			// Skip nodes that don't have any edges inside of them
			vtkErrorWithObjectMacro(this, << "No edges in: " << node);
			continue;
		}

		if (!(leaf_counter % 100)) {
			this->UpdateProgress(static_cast<double>(nodeData->InvolvedEdgesSize()) / static_cast<double>(Cache.number_of_leaves));
			if (this->GetAbortExecute())
			{
				return 0;
			}
		}

		bbox = Cache.octree->bbox(node);

		cell_volume = volume(bbox);

		cell_changed_flow = (nodeData->damaged_flow + nodeData->healthy_flow) > 0 ? (2 * (nodeData->damaged_flow - nodeData->healthy_flow) / (nodeData->damaged_flow + nodeData->healthy_flow)) : 0;



		// Filter by scalar range
		if (scalar_filter_enabled) {
			float min = scalar_range[0];
			float max = scalar_range[1];

			if (this->PointDataArraySelection->ArrayIsEnabled(array_name_healthy_flow)) {
				if (nodeData->healthy_flow < min || nodeData->healthy_flow > max) {
					continue;
				}
			}
			if (this->PointDataArraySelection->ArrayIsEnabled(array_name_damaged_flow)) {
				if (nodeData->damaged_flow < min || nodeData->damaged_flow > max) {
					continue;
				}
			}
			if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flow_change)) {
				if (cell_changed_flow < min || cell_changed_flow > max) {
					continue;
				}
			}
			if (this->PointDataArraySelection->ArrayIsEnabled(array_name_segment_count)) {
				if (nodeData->InvolvedEdgesSize() < min || nodeData->InvolvedEdgesSize() > max) {
					continue;
				}
			}
			if (this->PointDataArraySelection->ArrayIsEnabled(array_name_octree_level)) {
				if (node.depth() < min || node.depth() > max) {
					continue;
				}
			}
		}


		// Hexahedron
		box_x0 = bbox.xmin();
		box_y0 = bbox.ymin();
		box_z0 = bbox.zmin();
		box_x1 = bbox.xmax();
		box_y1 = bbox.ymax();
		box_z1 = bbox.zmax();

		pointCoordinates.clear();
		pointCoordinates.push_back({ {box_x0, box_y0, box_z0} }); // Face 1
		pointCoordinates.push_back({ {box_x1, box_y0, box_z0} });
		pointCoordinates.push_back({ {box_x1, box_y1, box_z0} });
		pointCoordinates.push_back({ {box_x0, box_y1, box_z0} });
		pointCoordinates.push_back({ {box_x0, box_y0, box_z1} }); // Face 2
		pointCoordinates.push_back({ {box_x1, box_y0, box_z1} });
		pointCoordinates.push_back({ {box_x1, box_y1, box_z1} });
		pointCoordinates.push_back({ {box_x0, box_y1, box_z1} });


		// Create a hexahedron from the points.
		vtkNew<vtkHexahedron> hex;

		for (int i = 0; i < pointCoordinates.size(); ++i)
		{
			all_vtk_points->InsertNextPoint(pointCoordinates[i].data());
			hex->GetPointIds()->SetId(i, all_vtk_points->GetNumberOfPoints() - 1);
		}

		// Add the hexahedron to a cell array.
		all_cells->InsertNextCell(hex);
		healthy_flow_cell_array->InsertNextValue(nodeData->healthy_flow);
		damaged_flow_cell_array->InsertNextValue(nodeData->damaged_flow);
		changed_flow_cell_array->InsertNextValue(cell_changed_flow);
		segment_count_cell_array->InsertNextValue(nodeData->InvolvedEdgesSize());
		depth_cell_array->InsertNextValue(node.depth());
		healthy_flow_area_array->InsertNextValue(nodeData->healthy_flow_area);
		damaged_flow_area_array->InsertNextValue(nodeData->damaged_flow_area);

		float area_diff = (nodeData->damaged_flow_area + nodeData->healthy_flow_area) > 0 ? ( 2 * (nodeData->damaged_flow_area - nodeData->healthy_flow_area) / (nodeData->damaged_flow_area + nodeData->healthy_flow_area)) : 0;
		flow_area_diff_array->InsertNextValue(area_diff);
		//flow_area_diff_array->InsertNextValue(nodeData->healthy_flow_area - nodeData->damaged_flow_area);


		radius_change_array->InsertNextValue(nodeData->radius_change);

		float avg_flow_change = (nodeData->average_damaged_flow + nodeData->average_healthy_flow) > 0 ? (2 * (nodeData->average_damaged_flow - nodeData->average_healthy_flow) / (nodeData->average_damaged_flow + nodeData->average_healthy_flow)) : 0;
		average_flow_change_array->InsertNextValue(avg_flow_change);

		float max_flow_change = (nodeData->max_damaged_flow + nodeData->max_healthy_flow) > 0 ? (2 * (nodeData->max_damaged_flow - nodeData->max_healthy_flow) / (nodeData->max_damaged_flow + nodeData->max_healthy_flow)) : 0;
		max_flow_change_array->InsertNextValue(max_flow_change);

		average_damaged_flow_array->InsertNextValue(nodeData->average_damaged_flow);

		flowin_edges_count_array->InsertNextValue(nodeData->inflow_edges_count);

		if (deleteNodeData) {
			delete nodeData;
		}
	}
	delete iterator;

	vtkWarningWithObjectMacro(this, << "Create vtkUnstructuredGrid");

	vtkInformation* outInfo = outputVector->GetInformationObject(0);
	vtkUnstructuredGrid* all_uGrid = vtkUnstructuredGrid::SafeDownCast(outInfo->Get(vtkDataObject::DATA_OBJECT()));

	all_uGrid->SetPoints(all_vtk_points);
	all_uGrid->SetCells(VTK_HEXAHEDRON, all_cells);
	all_uGrid->GetCellData()->AddArray(healthy_flow_cell_array);
	all_uGrid->GetCellData()->AddArray(damaged_flow_cell_array);
	all_uGrid->GetCellData()->AddArray(changed_flow_cell_array);
	all_uGrid->GetCellData()->AddArray(segment_count_cell_array);
	all_uGrid->GetCellData()->AddArray(depth_cell_array);

	all_uGrid->GetCellData()->AddArray(healthy_flow_area_array);
	all_uGrid->GetCellData()->AddArray(damaged_flow_area_array);
	all_uGrid->GetCellData()->AddArray(flow_area_diff_array);

	all_uGrid->GetCellData()->AddArray(radius_change_array);

	all_uGrid->GetCellData()->AddArray(average_flow_change_array);

	all_uGrid->GetCellData()->AddArray(max_flow_change_array);

	all_uGrid->GetCellData()->AddArray(average_damaged_flow_array);

	all_uGrid->GetCellData()->AddArray(flowin_edges_count_array);


	// Show edges as lines
	if (showEdges) {
		My_Octree_iterator* iterator2 = nullptr;
		if (maxOctreeLevelsToDisplay > 0) {
			iterator2 = new Full_Level_iterator(maxOctreeLevelsToDisplay, Cache.octree->root());
		}
		else {
			iterator2 = new Leaves_iterator(Cache.octree);
		}
		//for (Octree::Node node : Cache.octree->traverse<CGAL::Orthtrees::Leaves_traversal>()) {
		for (Node node = iterator2->next(); !node.is_null(); node = iterator2->next()) {
			leaf_counter++;
			bool deleteNodeData = false;
			if (!node.is_leaf()) {
				continue;
			}
			NodeData* nodeData = get_from_octree_cell(&Cache.node_data_map, node).get();
			if (!nodeData) {
				continue;
			}
			if (nodeData->InvolvedEdgesSize() == 0) {
				continue;
			}


			// TODO this is very slow, which part is slow?
			// allocations?
			if (node.depth() <= showEdgesUntilLevel) {
				if (!deleteNodeData && nodeData->InvolvedEdgesSize()) {
					for (int segment_i = 0; segment_i < nodeData->InvolvedEdgesSize(); segment_i++) {
						IntersectionData* intersectionData = nodeData->GetInvolvedEdge(segment_i);
						if (segments_displayed.find(intersectionData->segmentIndex) == segments_displayed.end()) {
							segments_displayed[intersectionData->segmentIndex] = true;
						}
						else {
							// Segment already shown
							continue;
						}

						Segment segment = Cache.segments[intersectionData->segmentIndex];
						auto startPoint = segment.point(0);
						auto endPoint = segment.point(1);

						all_vtk_points->InsertNextPoint(startPoint.x(), startPoint.y(), startPoint.z());
						all_vtk_points->InsertNextPoint(endPoint.x(), endPoint.y(), endPoint.z());

						vtkSmartPointer<vtkLine> line = vtkSmartPointer<vtkLine>::New();
						line->GetPointIds()->SetNumberOfIds(2);
						line->GetPointIds()->SetId(0, all_vtk_points->GetNumberOfPoints() - 2);
						line->GetPointIds()->SetId(1, all_vtk_points->GetNumberOfPoints() - 1);
						all_uGrid->InsertNextCell(VTK_POLY_LINE, line->GetPointIds());

						/*
						healthy_flow_cell_array->InsertNextValue(nodeData->healthy_flow);
						damaged_flow_cell_array->InsertNextValue(nodeData->damaged_flow);
						float cell_changed_flow = 2 * (nodeData->damaged_flow - nodeData->healthy_flow) / (nodeData->damaged_flow + nodeData->healthy_flow);
						changed_flow_cell_array->InsertNextValue(cell_changed_flow);
						segment_count_cell_array->InsertNextValue(1);
						depth_cell_array->InsertNextValue(node.depth());

						healthy_flow_area_array->InsertNextValue(nodeData->healthy_flow_area);
						damaged_flow_area_array->InsertNextValue(nodeData->damaged_flow_area);
						flow_area_diff_array->InsertNextValue(nodeData->healthy_flow_area - nodeData->damaged_flow_area);

						radius_change_array->InsertNextValue(nodeData->radius_change);

						float avg_flow_change = 2 * (nodeData->average_damaged_flow - nodeData->average_healthy_flow) / (nodeData->average_damaged_flow + nodeData->average_healthy_flow);
						average_flow_change_array->InsertNextValue(avg_flow_change);

						float max_flow_change = 2 * (nodeData->max_damaged_flow - nodeData->max_healthy_flow) / (nodeData->max_damaged_flow + nodeData->max_healthy_flow);
						max_flow_change_array->InsertNextValue(max_flow_change);

						average_damaged_flow_array->InsertNextValue(nodeData->average_damaged_flow);
						*/

						// NAN values
						const float nan = std::numeric_limits<float>::quiet_NaN();
						healthy_flow_cell_array->InsertNextValue(nan);
						damaged_flow_cell_array->InsertNextValue(nan);
						changed_flow_cell_array->InsertNextValue(nan);
						segment_count_cell_array->InsertNextValue(1);
						depth_cell_array->InsertNextValue(node.depth());
						healthy_flow_area_array->InsertNextValue(nan);
						damaged_flow_area_array->InsertNextValue(nan);
						flow_area_diff_array->InsertNextValue(nan);
						radius_change_array->InsertNextValue(nan);
						average_flow_change_array->InsertNextValue(nan);
						max_flow_change_array->InsertNextValue(nan);
						average_damaged_flow_array->InsertNextValue(nan);
						flowin_edges_count_array->InsertNextValue(nan);


					}
				}
			}


		}
		delete iterator2;
	}




	if (this->PointDataArraySelection->GetNumberOfArrays() == 0) {

		this->PointDataArraySelection->AddArray(healthy_flow_cell_array->GetName());
		this->PointDataArraySelection->AddArray(damaged_flow_cell_array->GetName());
		this->PointDataArraySelection->AddArray(changed_flow_cell_array->GetName());
		this->PointDataArraySelection->AddArray(segment_count_cell_array->GetName());
		this->PointDataArraySelection->AddArray(depth_cell_array->GetName());

		DisableAllScalarSelectionArrays();
	}



	return 1;
}

// ----------------------------------------------------------------------------
void vtkVascReader::PrintSelf(std::ostream& os,
	vtkIndent indent)
{
	this->Superclass::PrintSelf(os, indent);
	os << "Filename:        " << FileName << std::endl;
}

// ------------------------------------------------------------------------------
int vtkVascReader::FillOutputPortInformation(int,
	vtkInformation* info)
{
	// Always returns a vtkUnstructuredGrid
	info->Set(vtkDataObject::DATA_TYPE_NAME(), "vtkUnstructuredGrid");
	return 1;
}

// ------------------------------------------------------------------------------
int vtkVascReader::RequestInformation(vtkInformation*,
	vtkInformationVector** inputVector,
	vtkInformationVector* outputVector)
{
	// TODO implement this method?
	return 1;
}

void vtkVascReader::UpdateFileName(char* currentFileName)
{
	Cache.SetFileName(currentFileName);
}


//----------------------------------------------------------------------------
int vtkVascReader::CanReadFile(const char* name)
{
	// Does the file exist?
	vtksys::SystemTools::Stat_t fs;
	if (vtksys::SystemTools::Stat(name, &fs) != 0)
	{
		vtkErrorWithObjectMacro(this, << "File does not exist!");
		return 0;
	}

	hid_t file = H5Fopen(name, H5F_ACC_RDONLY, H5P_DEFAULT);
	if (file < 0) {
		vtkErrorWithObjectMacro(this, << "File is not in hdf5 format!");
		H5Fclose(file);
		return 0;
	}

	hid_t dset = H5Dopen2(file, GEOM_GROUP_GEOM_ARRAY_PATH, H5P_DEFAULT);
	if (dset < 0) {
		vtkErrorWithObjectMacro(this, << "File is hdf5 format but does not contain '" << GEOM_GROUP_GEOM_ARRAY_PATH << "'!");
		H5Dclose(dset);
		H5Fclose(file);
		return 0;
	}

	H5Dclose(dset);
	H5Fclose(file);

	return 1;
}



//----------------------------------------------------------------------------
void vtkVascReader::DisableAllScalarSelectionArrays()
{
	this->PointDataArraySelection->DisableAllArrays();
}

//----------------------------------------------------------------------------
void vtkVascReader::EnableAllScalarSelectionArrays()
{
	this->PointDataArraySelection->EnableAllArrays();
}

//----------------------------------------------------------------------------
int vtkVascReader::GetNumberOfScalarSelectionArrays()
{
	return this->PointDataArraySelection->GetNumberOfArrays();
}

//----------------------------------------------------------------------------
const char* vtkVascReader::GetScalarSelectionArrayName(int index)
{
	return this->PointDataArraySelection->GetArrayName(index);
}

//----------------------------------------------------------------------------
int vtkVascReader::GetScalarSelectionArrayStatus(const char* name)
{
	return this->PointDataArraySelection->ArrayIsEnabled(name);
}

//----------------------------------------------------------------------------
void vtkVascReader::SetScalarSelectionArrayStatus(const char* name, int status)
{
	if (status)
	{
		this->PointDataArraySelection->EnableArray(name);
	}
	else
	{
		this->PointDataArraySelection->DisableArray(name);
	}
}

