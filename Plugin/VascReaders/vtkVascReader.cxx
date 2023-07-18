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
#include <boost/algorithm/string.hpp>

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
#include <vtkPointData.h>
#include <vtkCellData.h>
#include <vtkCellArrayIterator.h>
#include "hdf5.h"

#include "myTypes.h"


/*

TODO

Radius change logarithmic

min max as percentage (store in higher nodes)

write a readme

reload when fake point changed

*/


// Declare the plugin
vtkStandardNewMacro(vtkVascReader);


static const char GEOM_GROUP_GEOM_ARRAY_PATH[] = "/GEOM_GROUP/GEOM_ARRAY";
static const char DAMAGE_GROUP_DAMAGED_RADII_ARRAY_PATH[] = "/DAMAGE_GROUP/DAMAGED_RADII_ARRAY";
static const char FLOW_GROUP_HEALTHY_FLOW_ARRAY_PATH[] = "/FLOW_GROUP/HEALTHY_FLOW_ARRAY";
static const char FLOW_GROUP_HEALTHY_CONDUCTANCE_ARRAY_PATH[] = "/FLOW_GROUP/HEALTHY_CONDUCTANCE_ARRAY";
static const char FLOW_GROUP_DAMAGED_FLOW_ARRAY_PATH[] = "/FLOW_GROUP/DAMAGED_FLOW_ARRAY";
static const char FLOW_GROUP_DAMAGED_CONDUCTANCE_ARRAY_PATH[] = "/FLOW_GROUP/DAMAGED_CONDUCTANCE_ARRAY";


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
static const char array_name_average_healthy_flow[] = "Average Healthy Flow";
static const char array_name_average_damaged_flow[] = "Average Damaged Flow";

static const char array_name_flowin_edges[] = "Number of intersected edges without child edges";


static const char array_name_edges_healthy_radius[] = "Healthy radius";
static const char array_name_edges_damaged_radius[] = "Damaged radius";
static const char array_name_edges_radius_change[] = "Change: radius";
static const char array_name_edges_healthy_flow[] = "Healthy flow";
static const char array_name_edges_damaged_flow[] = "Damaged flow";
static const char array_name_edges_flow_change[] = "Change: flow";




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
	virtual ~My_Octree_iterator() {};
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

void vtkVascReader::fakePoint() {
	vtkWarningWithObjectMacro(this, << "fakePoint() ");
	char* cs = GetFakePoint();
	if (!cs) {
		vtkWarningWithObjectMacro(this, << "fakePoint() unset ");
		return;
	}
	vtkWarningWithObjectMacro(this, << "fakePoint() '"<<cs << "'");
	std::string str(cs);
	std::vector<std::string> results;

	boost::algorithm::split(results, str, boost::is_any_of(","));

	if (results.size() != 3) {
		vtkWarningWithObjectMacro(this, << "fakePoint() !=3 ");

		for (auto s : results) {
			vtkWarningWithObjectMacro(this, << "fakePoint() * '" << s << "'");
		}

		return;
	}
	try {
		boost::algorithm::trim(results[0]);
		boost::algorithm::trim(results[1]);
		boost::algorithm::trim(results[2]);

		float x = std::stof(results[0]);
		float y = std::stof(results[1]);
		float z = std::stof(results[2]);
		Cache.points.insert(Point(x, y, z));
	}
	catch (const std::invalid_argument& e) {
		vtkWarningWithObjectMacro(this, << "fakePoint() " << e.what());
		return;
	}
}


void vtkVascReader::read_healthy_flow(hid_t file) {
	const char* path = FLOW_GROUP_HEALTHY_FLOW_ARRAY_PATH;
	hid_t dset = H5Dopen2(file, path, H5P_DEFAULT);

	if (dset < 0) {
		path = FLOW_GROUP_HEALTHY_CONDUCTANCE_ARRAY_PATH;
		dset = H5Dopen2(file, path, H5P_DEFAULT);
	}

	hsize_t dims[10];
	hid_t space = H5Dget_space(dset);
	int ndims = H5Sget_simple_extent_dims(space, dims, NULL);
	hsize_t rows = dims[0];

	vtkWarningWithObjectMacro(this, << "HDF5 " << path << " dimensions:" << ndims);

	Cache.flow_healthy = (float*)malloc(sizeof(float) * rows);
	H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, space, H5P_DEFAULT, Cache.flow_healthy);
	H5Sclose(space);
	H5Dclose(dset);
}

void vtkVascReader::read_damaged_flow(hid_t file) {
	const char* path = FLOW_GROUP_DAMAGED_FLOW_ARRAY_PATH;
	hid_t dset = H5Dopen2(file, path, H5P_DEFAULT);

	if (dset < 0) {
		path = FLOW_GROUP_DAMAGED_CONDUCTANCE_ARRAY_PATH;
		dset = H5Dopen2(file, path, H5P_DEFAULT);
	}

	if (dset < 0) {
		Cache.flow_damaged = nullptr;
		return;
	}

	hsize_t dims[10];
	hid_t space = H5Dget_space(dset);
	int ndims = H5Sget_simple_extent_dims(space, dims, NULL);
	hsize_t rows = dims[0];

	vtkWarningWithObjectMacro(this, << "HDF5 " << path << " dimensions:" << ndims);

	Cache.flow_damaged = (float*)malloc(sizeof(float) * rows);
	H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, space, H5P_DEFAULT, Cache.flow_damaged);
	H5Sclose(space);
	H5Dclose(dset);
}

void vtkVascReader::read_damaged_radii(hid_t file) {
	hid_t dset = H5Dopen2(file, DAMAGE_GROUP_DAMAGED_RADII_ARRAY_PATH, H5P_DEFAULT);

	if (dset < 0) {
		Cache.radii_damaged = nullptr;
		return;
	}

	hsize_t dims[10];
	hid_t space = H5Dget_space(dset);
	int ndims = H5Sget_simple_extent_dims(space, dims, NULL);
	hsize_t rows = dims[0];

	vtkWarningWithObjectMacro(this, << "HDF5 " << DAMAGE_GROUP_DAMAGED_RADII_ARRAY_PATH << " dimensions:" << ndims);

	Cache.radii_damaged = (float*)malloc(sizeof(float) * rows);
	H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, space, H5P_DEFAULT, Cache.radii_damaged);
	H5Sclose(space);
	H5Dclose(dset);
}


void vtkVascReader::read_geometry(hid_t file) {
	hsize_t dims[10];


	hid_t dset = H5Dopen2(file, GEOM_GROUP_GEOM_ARRAY_PATH, H5P_DEFAULT);
	hid_t space = H5Dget_space(dset);
	int ndims = H5Sget_simple_extent_dims(space, dims, NULL);

	vtkWarningWithObjectMacro(this, << "HDF5 " << GEOM_GROUP_GEOM_ARRAY_PATH << " dimensions:" << ndims);

	hsize_t rows = dims[0];
	hsize_t cols = dims[1];
	Cache.rows = rows;

	//H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, space, H5P_DEFAULT, matrix); // Read all values at once

	Cache.points.reserve(rows / 2 > 5000000 ? 5000000 : rows / 2);

	auto vertex_point_map = MapVertexToPoint();
	vertex_point_map.reserve(rows / 2 > 5000000 ? 5000000 : rows / 2);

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
			p0 = create_point(&vertex_point_map, &Cache.points, v);
			v = { x1, y1, z1 };
			p1 = create_point(&vertex_point_map, &Cache.points, v);
			Cache.segments.push_back(Segment(p0, p1));
		}

		if (vertex_point_map.size() > 500000) {
			vtkWarningWithObjectMacro(this, << "Clearing points map");
			vertex_point_map.clear();
			vertex_point_map.reserve(500000);
		}

		// insert a fake point to move the octree into one direction
		fakePoint();

		// update progress bar
		this->UpdateProgress(static_cast<double>(offset[0]) / static_cast<double>(rows));
		if (this->GetAbortExecute())
		{
			return;
		}
	}


	vtkWarningWithObjectMacro(this, << "Reading geometry finished!");
	vtkWarningWithObjectMacro(this, << "Found " << Cache.points.number_of_points() << " points");
	vtkWarningWithObjectMacro(this, << "Found " << Cache.segments.size() << " edges");

	vertex_point_map.clear();

	free(buffer);
	H5Dclose(dset);
	H5Sclose(space);
	H5Sclose(bufferspace);
	H5Sclose(filespace);
}

void vtkVascReader::make_edge(const size_t segment_index,
	vtkNew<vtkPoints>& points,
	vtkNew<vtkCellArray>& cells,
	vtkNew<vtkFloatArray>& healthy_radius_array,
	vtkNew<vtkFloatArray>& damaged_radius_array,
	vtkNew<vtkFloatArray>& radius_change_array,
	vtkNew<vtkFloatArray>& healthy_flow_array,
	vtkNew<vtkFloatArray>& damaged_flow_array,
	vtkNew<vtkFloatArray>& flow_change_array) {

	float r = Cache.radius[segment_index];
	float r_damaged = Cache.radii_damaged[segment_index];
	float r_change = (r_damaged + r) > 0 ? 2 * (r_damaged - r) / (r_damaged + r) : 0;
	float flow = Cache.flow_healthy[segment_index];
	float flow_damaged = Cache.flow_damaged[segment_index];
	float flow_change = (flow_damaged + flow) > 0 ? (2 * (flow_damaged - flow) / (flow_damaged + flow)) : 0;

	Segment segment = Cache.segments[segment_index];
	auto& startPoint = segment.point(0);
	auto& endPoint = segment.point(1);

	points->InsertNextPoint(startPoint.x(), startPoint.y(), startPoint.z());
	points->InsertNextPoint(endPoint.x(), endPoint.y(), endPoint.z());

	vtkNew<vtkPolyLine> polyLine;
	polyLine->GetPointIds()->SetNumberOfIds(2);
	polyLine->GetPointIds()->SetId(0, points->GetNumberOfPoints() - 2);
	polyLine->GetPointIds()->SetId(1, points->GetNumberOfPoints() - 1);
	cells->InsertNextCell(polyLine);

	healthy_radius_array->InsertNextValue(r);
	healthy_radius_array->InsertNextValue(r);
	damaged_radius_array->InsertNextValue(r_damaged);
	damaged_radius_array->InsertNextValue(r_damaged);

	radius_change_array->InsertNextValue(r_change);
	healthy_flow_array->InsertNextValue(flow);
	damaged_flow_array->InsertNextValue(flow_damaged);
	flow_change_array->InsertNextValue(flow_change);
}




void vtkVascReader::SelectionModifiedCallback(
	vtkObject* obj, unsigned long i, void* clientdata, void*)
{
	// TODO notify array selection changed

	//auto self = static_cast<vtkVascReader*>(clientdata);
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
	FakePoint = nullptr;
	SetNumberOfInputPorts(0);
	SetNumberOfOutputPorts(2);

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
// Read the complete dataset into memory
// Calculates an octree
// Generates a vtkUnstructuredGrid containing the octree
int vtkVascReader::RequestData(vtkInformation* vtkNotUsed(request),
	vtkInformationVector** vtkNotUsed(inputVector),
	vtkInformationVector* outputVector)
{
	vtkWarningWithObjectMacro(this, << "vtkVascReader::RequestData()");

	double* scalar_range = GetScalarRange();
	bool scalar_filter_enabled = GetScalarFilterEnabled() > 0;
	bool scalar_filter_inverted = GetScalarFilterInverted() > 0;
	if (scalar_filter_enabled) vtkWarningWithObjectMacro(this, << "ScalarRange: " << scalar_range[0] << " - " << scalar_range[1] << (scalar_filter_inverted ? " inverted" : ""));

	int maxOctreeLevelsToDisplay = GetMaxOctreeLevelsToDisplay();
	maxOctreeLevelsToDisplay = maxOctreeLevelsToDisplay < 0 ? 0 : maxOctreeLevelsToDisplay;

	char* filename = GetFileName();

	vtkWarningWithObjectMacro(this, << "Cache.SetFileName( " << filename << " )");
	Cache.SetFileName(filename);

	int bucketSize = GetBucketSize();
	bucketSize = bucketSize > 0 ? bucketSize : 1;

	vtkWarningWithObjectMacro(this, << "Cache.SetBucketSize( " << bucketSize << " )");
	Cache.SetBucketSize(bucketSize);

	int showEdgesUntilLevel = GetShowEdgesLevel();
	bool showEdges = GetShowEdgesEnabled() > 0 && showEdgesUntilLevel > 0;
	vtkWarningWithObjectMacro(this, << "Show edges: " << (showEdges ? "yes " : "no ") << (showEdges ? GetShowEdgesLevel() : 0));

	hid_t file = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);

	vtkWarningWithObjectMacro(this, << "Cache.ShouldReloadOctree()): " << (Cache.ShouldReloadOctree() ? "true" : "false"));
	if (Cache.ShouldReloadOctree()) {

		read_geometry(file);

		// If bucket size is 0 (the default value), then set it to a reasonable value
		if (GetBucketSize() == 0) {
			bucketSize = Cache.rows / 1000;
			SetBucketSize(bucketSize);
			Cache.SetBucketSize(bucketSize);
			vtkWarningWithObjectMacro(this, << "Bucket size set to " << bucketSize);
		}

		// Create an octree from the points
		UpdateProgress(0.5);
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
		vtkWarningWithObjectMacro(this, << "Octree refined, new depth: " << Cache.octree->depth());

		// Add edges into octree
		SetProgressText("Sort edges into octree");
		UpdateProgress(0.01);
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

		UpdateProgress(0.0);

		SetProgressText("Read flow values");
		if (!Cache.flow_healthy) {
			vtkWarningWithObjectMacro(this, << "Read flow values from HDF5");
			read_healthy_flow(file);
		}

		SetProgressText("Read damaged flow values");
		if (!Cache.flow_damaged) {
			vtkWarningWithObjectMacro(this, << "Read damaged flow values from HDF5");
			read_damaged_flow(file);
		}

		if (Cache.flow_damaged == nullptr) {
			vtkWarningWithObjectMacro(this, << "!!! This file has no damaged flow, using healthy flow.");
			Cache.flow_damaged = (float*)malloc(sizeof(float) * Cache.rows);
			memcpy(Cache.flow_healthy, Cache.flow_damaged, sizeof(float) * Cache.rows);
		}

		if (!Cache.radii_damaged) {
			vtkWarningWithObjectMacro(this, << "Read damaged radii values from HDF5");
			read_damaged_radii(file);
		}

		if (Cache.radii_damaged == nullptr) {
			vtkWarningWithObjectMacro(this, << "!!! This file has no damaged radii, using healthy radii.");
			Cache.radii_damaged = (float*)malloc(sizeof(float) * Cache.rows);
			memcpy(Cache.radius, Cache.radii_damaged, sizeof(float) * Cache.rows);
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
		SetProgressText("Traverse octree and calculate intersections...");

		if (Cache.number_of_leaves < 0) {
			auto iter = Cache.octree->traverse<CGAL::Orthtrees::Leaves_traversal>();
			Cache.number_of_leaves = std::distance(iter.begin(), iter.end());
		}

		if (Cache.number_of_leaves < 65) {
			vtkErrorWithObjectMacro(this, << "Bucket size '" << bucketSize << "' is too small resulting in only " << Cache.number_of_leaves << " octree leaves");
		}
		else {
			vtkWarningWithObjectMacro(this, << "#Leaves: " << Cache.number_of_leaves);
		}

		SetProgressText(("Traverse octree and calculate intersections... #" + std::to_string(Cache.number_of_leaves)).c_str());
		UpdateProgress(0.0);

		int leaf_counter = 0;

		/*
		This loop traverses all the leaves of the octree and calculates the intersections for each leaf.
		It is parallelized using std::execution::par_unseq. Most of the loop only reads from std-containers
		which can be done without locking the threads. The last line of the loop is locked with a mutex to
		store the results in a std-container (it map an octree cell to a NodeData object).
		For an sequential execution, std::execution::par_unse can be replaced with std::execution::seq.
		*/
		auto tr = Cache.octree->traverse<CGAL::Orthtrees::Leaves_traversal>();
		std::for_each(std::execution::par_unseq, tr.begin(), tr.end(), [&](Octree::Node& leaf) -> void {
			if (this->GetAbortExecute()) {
				return;
			}

			// Calculate intersection of the edges (Segments) with the cell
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
				return;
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
			if (!(leaf_counter % 100)) {
				vtkWarningWithObjectMacro(this, << "Calculate intersections " << (100.0 * static_cast<double>(leaf_counter) / static_cast<double>(Cache.number_of_leaves)) << " %");
				this->UpdateProgress(static_cast<double>(leaf_counter) / static_cast<double>(Cache.number_of_leaves));
			}
			});


		vtkWarningWithObjectMacro(this, << "Intersections calculated! ");


		/* 
		Calculate min/max values for higher nodes
		*/
		leaf_counter = 0;
		tr = Cache.octree->traverse<CGAL::Orthtrees::Leaves_traversal>();
		std::for_each(std::execution::seq, tr.begin(), tr.end(), [&](Octree::Node& leaf) -> void {
			if (this->GetAbortExecute()) {
				return;
			}


			Octree::Node& node = leaf;

			while (!(node = node.parent()).is_null()) {


				NodeData* nodeData = Cache.get_from_octree_cell(node).get();

				if (nodeData) {

				}


			}
			/*

			leaf_counter++;
			if (!leaf.is_leaf()) {
				// Accumulate data from children leaves
				deleteNodeData = true;
				nodeData = new NodeData();

				float damaged_flow_sum = 0.0;
				float healthy_flow_sum = 0.0;
				int node_counter = 0;
				size_t seg_counter = 0;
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
				continue;
			}

			if (!(leaf_counter % 100)) {
				this->UpdateProgress(static_cast<double>(nodeData->InvolvedEdgesSize()) / static_cast<double>(Cache.number_of_leaves));
				if (this->GetAbortExecute())
				{
					return 0;
				}
			}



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

			*/
			leaf_counter++;
			if (!(leaf_counter % 100)) {
				vtkWarningWithObjectMacro(this, << "Calculate min/max " << (100.0 * static_cast<double>(leaf_counter) / static_cast<double>(Cache.number_of_leaves)) << " %");
				this->UpdateProgress(static_cast<double>(leaf_counter) / static_cast<double>(Cache.number_of_leaves));
			}

			});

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
	vtkNew<vtkFloatArray> average_healthy_flow_array;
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
	average_healthy_flow_array->SetName(array_name_average_healthy_flow);
	average_damaged_flow_array->SetName(array_name_average_damaged_flow);
	flowin_edges_count_array->SetName(array_name_flowin_edges);

	float box_x0, box_y0, box_z0, box_x1, box_y1, box_z1;
	float cell_volume, cell_changed_flow;
	CGAL::Bbox_3 bbox;
	std::vector<std::array<float, 3>> pointCoordinates;
	int leaf_counter = 0;
	NodeData* nodeData = nullptr;
	bool deleteNodeData = false;

	My_Octree_iterator* iterator = nullptr;
	if (maxOctreeLevelsToDisplay > 0) {
		iterator = new Full_Level_iterator(maxOctreeLevelsToDisplay, Cache.octree->root());
	}
	else {
		iterator = new Leaves_iterator(Cache.octree);
	}

	for (Node node = iterator->next(); !node.is_null(); node = iterator->next()) {
		leaf_counter++;
		if (!node.is_leaf()) {
			// Accumulate data from children leaves
			deleteNodeData = true;
			nodeData = new NodeData();

			float damaged_flow_sum = 0.0;
			float healthy_flow_sum = 0.0;
			int node_counter = 0;
			size_t seg_counter = 0;
			for (Octree::Node subNode : traverse_from(CGAL::Orthtrees::Leaves_traversal(), node)) {
				NodeData* subNodeData = Cache.get_from_octree_cell(subNode).get();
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
			nodeData = Cache.get_from_octree_cell(node).get();
		}

		if (!nodeData) {
			if (!node.is_leaf())
				vtkErrorWithObjectMacro(this, << "No node data: " << node);
			continue;
		}

		if (nodeData->InvolvedEdgesSize() == 0) {
			// Skip nodes that don't have any edges inside of them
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

		float area_diff = (nodeData->damaged_flow_area + nodeData->healthy_flow_area) > 0 ? (2 * (nodeData->damaged_flow_area - nodeData->healthy_flow_area) / (nodeData->damaged_flow_area + nodeData->healthy_flow_area)) : 0;

		float max_flow_change = (nodeData->max_damaged_flow + nodeData->max_healthy_flow) > 0 ? (2 * (nodeData->max_damaged_flow - nodeData->max_healthy_flow) / (nodeData->max_damaged_flow + nodeData->max_healthy_flow)) : 0;

		float avg_flow_change = (nodeData->average_damaged_flow + nodeData->average_healthy_flow) > 0 ? (2 * (nodeData->average_damaged_flow - nodeData->average_healthy_flow) / (nodeData->average_damaged_flow + nodeData->average_healthy_flow)) : 0;



		// Filter by scalar range
		if (scalar_filter_enabled) {
			float min = scalar_range[0];
			float max = scalar_range[1];

			if (!scalar_filter_inverted) {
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
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_heathly_flow_area)) {
					if (nodeData->healthy_flow_area < min || nodeData->healthy_flow_area > max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_damaged_flow_area)) {
					if (nodeData->damaged_flow_area < min || nodeData->damaged_flow_area > max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_radius_change)) {
					if (nodeData->radius_change < min || nodeData->radius_change > max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_healthy_flow)) {
					if (nodeData->average_healthy_flow < min || nodeData->average_healthy_flow > max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_damaged_flow)) {
					if (nodeData->average_damaged_flow < min || nodeData->average_damaged_flow > max) {
						continue;
					}
				}

				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_damaged_flow)) {
					if (nodeData->average_damaged_flow < min || nodeData->average_damaged_flow > max) {
						continue;
					}
				}

				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flow_area_diff)) {
					if (area_diff < min || area_diff > max) {
						continue;
					}
				}

				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_flow_change)) {
					if (avg_flow_change < min || avg_flow_change > max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_max_flow_change)) {
					if (max_flow_change < min || max_flow_change > max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_max_flow_change)) {
					if (max_flow_change < min || max_flow_change > max) {
						continue;
					}
				}
			}
			else {
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_healthy_flow)) {
					if (nodeData->healthy_flow > min && nodeData->healthy_flow < max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_damaged_flow)) {
					if (nodeData->damaged_flow > min && nodeData->damaged_flow < max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flow_change)) {
					if (cell_changed_flow > min && cell_changed_flow < max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_segment_count)) {
					if (nodeData->InvolvedEdgesSize() > min && nodeData->InvolvedEdgesSize() < max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_octree_level)) {
					if (node.depth() > min && node.depth() < max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_heathly_flow_area)) {
					if (nodeData->healthy_flow_area > min && nodeData->healthy_flow_area < max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_damaged_flow_area)) {
					if (nodeData->damaged_flow_area > min && nodeData->damaged_flow_area < max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_radius_change)) {
					if (nodeData->radius_change > min && nodeData->radius_change < max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_healthy_flow)) {
					if (nodeData->average_healthy_flow > min && nodeData->average_healthy_flow < max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_damaged_flow)) {
					if (nodeData->average_damaged_flow > min && nodeData->average_damaged_flow < max) {
						continue;
					}
				}

				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_damaged_flow)) {
					if (nodeData->average_damaged_flow > min && nodeData->average_damaged_flow < max) {
						continue;
					}
				}

				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flow_area_diff)) {
					if (area_diff > min && area_diff < max) {
						continue;
					}
				}

				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_flow_change)) {
					if (avg_flow_change > min && avg_flow_change < max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_max_flow_change)) {
					if (max_flow_change > min && max_flow_change < max) {
						continue;
					}
				}
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_max_flow_change)) {
					if (max_flow_change > min && max_flow_change < max) {
						continue;
					}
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
		segment_count_cell_array->InsertNextValue(static_cast<int>(nodeData->InvolvedEdgesSize()));
		depth_cell_array->InsertNextValue(node.depth());
		healthy_flow_area_array->InsertNextValue(nodeData->healthy_flow_area);
		damaged_flow_area_array->InsertNextValue(nodeData->damaged_flow_area);

		flow_area_diff_array->InsertNextValue(area_diff);
		//flow_area_diff_array->InsertNextValue(nodeData->healthy_flow_area - nodeData->damaged_flow_area);

		radius_change_array->InsertNextValue(nodeData->radius_change);
		average_flow_change_array->InsertNextValue(avg_flow_change);

		max_flow_change_array->InsertNextValue(max_flow_change);

		average_healthy_flow_array->InsertNextValue(nodeData->average_healthy_flow);
		average_damaged_flow_array->InsertNextValue(nodeData->average_damaged_flow);

		flowin_edges_count_array->InsertNextValue(nodeData->inflow_edges_count);

		if (deleteNodeData) {
			delete nodeData;
		}
	}
	delete iterator;



	if (false) {
		float min = 3;
		float max = 5;

		vtkNew<vtkCellArray> all_cells2;
		vtkNew<vtkPoints> all_vtk_points2;
		vtkNew<vtkFloatArray> healthy_flow_cell_array2;
		vtkNew<vtkFloatArray> damaged_flow_cell_array2;
		vtkNew<vtkFloatArray> changed_flow_cell_array2;
		vtkNew<vtkIntArray> segment_count_cell_array2;
		vtkNew<vtkIntArray> depth_cell_array2;
		vtkNew<vtkFloatArray> healthy_flow_area_array2;
		vtkNew<vtkFloatArray> damaged_flow_area_array2;
		vtkNew<vtkFloatArray> flow_area_diff_array2;
		vtkNew<vtkFloatArray> radius_change_array2;
		vtkNew<vtkFloatArray> average_flow_change_array2;
		vtkNew<vtkFloatArray> max_flow_change_array2;
		vtkNew<vtkFloatArray> average_healthy_flow_array2;
		vtkNew<vtkFloatArray> average_damaged_flow_array2;
		vtkNew<vtkIntArray> flowin_edges_count_array2;

		auto iter = vtk::TakeSmartPointer(all_cells->NewIterator());
		int i = 0;
		for (iter->GoToFirstCell(), i = 0; !iter->IsDoneWithTraversal(); iter->GoToNextCell(), ++i)
		{
			if (depth_cell_array->GetValue(i) < min && depth_cell_array->GetValue(i) > max) {
				continue;
			}

			vtkIdList* pts = nullptr;
			all_cells->GetCell(i, pts);
			all_cells2->InsertNextCell(pts);
			healthy_flow_cell_array2->InsertNextValue(healthy_flow_cell_array->GetValue(i));
			damaged_flow_cell_array2->InsertNextValue(damaged_flow_cell_array->GetValue(i));
			changed_flow_cell_array2->InsertNextValue(changed_flow_cell_array->GetValue(i));
			segment_count_cell_array2->InsertNextValue(segment_count_cell_array->GetValue(i));
			depth_cell_array2->InsertNextValue(depth_cell_array->GetValue(i));
			healthy_flow_area_array2->InsertNextValue(healthy_flow_area_array->GetValue(i));
			damaged_flow_area_array2->InsertNextValue(damaged_flow_area_array->GetValue(i));
			flow_area_diff_array2->InsertNextValue(flow_area_diff_array->GetValue(i));
			radius_change_array2->InsertNextValue(radius_change_array->GetValue(i));
			average_flow_change_array2->InsertNextValue(average_flow_change_array->GetValue(i));
			max_flow_change_array2->InsertNextValue(max_flow_change_array2->GetValue(i));
			average_healthy_flow_array2->InsertNextValue(average_healthy_flow_array->GetValue(i));
			average_damaged_flow_array2->InsertNextValue(average_damaged_flow_array->GetValue(i));
			flowin_edges_count_array2->InsertNextValue(flowin_edges_count_array->GetValue(i));
		}


		//TODO
		all_cells->Reset();
		healthy_flow_cell_array->Reset();
		healthy_flow_cell_array2->DeepCopy(healthy_flow_cell_array);
		all_cells2->DeepCopy(all_cells);

	}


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
	all_uGrid->GetCellData()->AddArray(average_healthy_flow_array);
	all_uGrid->GetCellData()->AddArray(average_damaged_flow_array);
	all_uGrid->GetCellData()->AddArray(flowin_edges_count_array);



	// Show edges as lines
	if (showEdges) {
		vtkWarningWithObjectMacro(this, << "Showing edges from " << showEdgesUntilLevel << " of "<< Cache.octree->depth() << " levels");
		vtkInformation* edges_outInfo = outputVector->GetInformationObject(1);
		vtkPolyData* polyData = vtkPolyData::SafeDownCast(edges_outInfo->Get(vtkDataObject::DATA_OBJECT()));
		vtkNew<vtkPoints> edges_vtk_points;
		vtkNew<vtkCellArray> edges_vtk_cells;

		vtkNew<vtkFloatArray> healthy_radius_array;
		vtkNew<vtkFloatArray> damaged_radius_array;
		vtkNew<vtkFloatArray> radius_change_array;
		vtkNew<vtkFloatArray> flow_change_array;
		vtkNew<vtkFloatArray> healthy_flow_array;
		vtkNew<vtkFloatArray> damaged_flow_array;
		healthy_radius_array->SetName(array_name_edges_healthy_radius);
		damaged_radius_array->SetName(array_name_edges_damaged_radius);
		radius_change_array->SetName(array_name_edges_radius_change);
		healthy_flow_array->SetName(array_name_edges_healthy_flow);
		damaged_flow_array->SetName(array_name_edges_damaged_flow);
		flow_change_array->SetName(array_name_edges_flow_change);

		if (showEdgesUntilLevel < Cache.octree->depth()) {
			// Only only edges from the specified level or smaller level
			edges_vtk_cells->AllocateEstimate(100, 2);
			edges_vtk_points->Allocate(200);

			std::unordered_map<size_t, bool> segments_displayed;
			My_Octree_iterator* octree_iterator = nullptr;
			if (maxOctreeLevelsToDisplay > 0) {
				octree_iterator = new Full_Level_iterator(maxOctreeLevelsToDisplay, Cache.octree->root());
			}
			else {
				octree_iterator = new Leaves_iterator(Cache.octree);
			}
			for (Node node = octree_iterator->next(); !node.is_null(); node = octree_iterator->next()) {
				leaf_counter++;
				if (!node.is_leaf()) {
					continue;
				}
				NodeData* nodeData = Cache.get_from_octree_cell(node).get();
				if (!nodeData) {
					continue;
				}
				if (nodeData->InvolvedEdgesSize() == 0) {
					continue;
				}

				if (node.depth() <= showEdgesUntilLevel && nodeData->InvolvedEdgesSize()) {
					for (int segment_i = 0; segment_i < nodeData->InvolvedEdgesSize(); segment_i++) {
						IntersectionData* intersectionData = nodeData->GetInvolvedEdge(segment_i);
						if (segments_displayed.find(intersectionData->segmentIndex) == segments_displayed.end()) {
							segments_displayed[intersectionData->segmentIndex] = true;
							make_edge(intersectionData->segmentIndex,
								edges_vtk_points,
								edges_vtk_cells,
								healthy_radius_array,
								damaged_radius_array,
								radius_change_array,
								healthy_flow_array,
								damaged_flow_array,
								flow_change_array
								);
						}
					}
				}
			}
			delete octree_iterator;
		}
		else {
			// Show all edges
			edges_vtk_cells->AllocateEstimate(Cache.segments.size(), 2);
			edges_vtk_points->Allocate(2 * Cache.segments.size());
			for (size_t i = 0, len = Cache.segments.size(); i < len; ++i) {
				make_edge(i, edges_vtk_points,
					edges_vtk_cells,
					healthy_radius_array,
					damaged_radius_array,
					radius_change_array,
					healthy_flow_array,
					damaged_flow_array,
					flow_change_array);
			}
		}

		polyData->SetPoints(edges_vtk_points);
		polyData->GetPointData()->AddArray(healthy_radius_array);
		polyData->GetPointData()->AddArray(damaged_radius_array);
		polyData->SetLines(edges_vtk_cells);
		polyData->GetCellData()->AddArray(radius_change_array);
		polyData->GetCellData()->AddArray(healthy_flow_array);
		polyData->GetCellData()->AddArray(damaged_flow_array);
		polyData->GetCellData()->AddArray(flow_change_array);

	}

	else {
		// TOOD show a warning that edges are disabled
	}


	if (this->PointDataArraySelection->GetNumberOfArrays() == 0) {

		this->PointDataArraySelection->AddArray(healthy_flow_cell_array->GetName());
		this->PointDataArraySelection->AddArray(damaged_flow_cell_array->GetName());
		this->PointDataArraySelection->AddArray(changed_flow_cell_array->GetName());
		this->PointDataArraySelection->AddArray(segment_count_cell_array->GetName());
		this->PointDataArraySelection->AddArray(depth_cell_array->GetName());
		this->PointDataArraySelection->AddArray(healthy_flow_area_array->GetName());
		this->PointDataArraySelection->AddArray(damaged_flow_area_array->GetName());
		this->PointDataArraySelection->AddArray(flow_area_diff_array->GetName());
		this->PointDataArraySelection->AddArray(radius_change_array->GetName());
		this->PointDataArraySelection->AddArray(average_flow_change_array->GetName());
		this->PointDataArraySelection->AddArray(max_flow_change_array->GetName());
		this->PointDataArraySelection->AddArray(average_healthy_flow_array->GetName());
		this->PointDataArraySelection->AddArray(average_damaged_flow_array->GetName());
		DisableAllScalarSelectionArrays();
	}



	return 1;
}

// ----------------------------------------------------------------------------
void vtkVascReader::PrintSelf(std::ostream& os,
	vtkIndent indent)
{
	this->Superclass::PrintSelf(os, indent);
	os << "Filename:             " << FileName << std::endl;
	os << "Number of edges:      " << Cache.rows << std::endl;
	os << "Bucket size:          " << BucketSize << std::endl;
	os << "Octree:               " << Cache.octree << std::endl;
	os << "Number of leaves:     " << Cache.number_of_leaves << std::endl;
	os << "ShouldReloadOctree:   " << (Cache.ShouldReloadOctree() ? "true" : "false") << std::endl;
	os << "ShouldReloadCells:    " << (Cache.ShouldReloadCells() ? "true" : "false") << std::endl;
}

// ------------------------------------------------------------------------------
int vtkVascReader::FillOutputPortInformation(int port,
	vtkInformation* info)
{
	if (port == 1) {
		info->Set(vtkDataObject::DATA_TYPE_NAME(), "vtkPolyData");
	}
	else {
		info->Set(vtkDataObject::DATA_TYPE_NAME(), "vtkUnstructuredGrid");
	}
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

