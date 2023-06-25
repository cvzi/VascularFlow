// SPDX-License-Identifier: GPL-3.0-or-later
#include <ostream>
#include <sstream>
#include <string>
#include <iostream>
#include <list>
#include <tuple>
#include <unordered_map>
#include <stack>
#include <math.h>
#include <iterator>
#include <limits>
#include <algorithm>
#include <memory>

#include <chrono>

#if __has_include(<execution>)
#include <execution>
#endif


#include <boost/functional/hash.hpp>
#include <boost/iterator/function_output_iterator.hpp>
#include <boost/optional/optional_io.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/algorithm/string.hpp>
#include <boost/format.hpp>

#include <vtkInformationVector.h>
#include <vtkCallbackCommand.h>
#include <vtkCommand.h>
#include <vtkDataArraySelection.h>
#include <vtkInformation.h>
#include <vtkSmartPointer.h>
#include <vtkHexahedron.h>
#include <vtkUnstructuredGrid.h>
#include <vtkPolyLine.h>
#include <vtkPolyData.h>
#include <vtkPointData.h>
#include <vtkCellData.h>
#include <vtksys/SystemTools.hxx>
#include <vtk_hdf5.h>

#include "vtkVascularOctree.h"
#include "myTypes.h"
#include "OctreeIterator.h"




// Decide reading precision for HDF5 files
#if defined(USE_DOUBLE_PRECISION)
#define H5_NATIVE_REAL H5T_NATIVE_DOUBLE
#else
#define H5_NATIVE_REAL H5T_NATIVE_FLOAT
#endif


// Declare the plugin
vtkStandardNewMacro(vtkVascularOctree);


static const char GEOM_GROUP_GEOM_ARRAY_PATH[] = "/GEOM_GROUP/GEOM_ARRAY";
static const char DAMAGE_GROUP_DAMAGED_RADII_ARRAY_PATH[] = "/DAMAGE_GROUP/DAMAGED_RADII_ARRAY";
static const char FLOW_GROUP_HEALTHY_FLOW_ARRAY_PATH[] = "/FLOW_GROUP/HEALTHY_FLOW_ARRAY";
static const char FLOW_GROUP_HEALTHY_FLOW_ARRAY_PATH2[] = "/FLOW_GROUP/HEALTHY_FLOWS_ARRAY";
static const char FLOW_GROUP_HEALTHY_CONDUCTANCE_ARRAY_PATH[] = "/FLOW_GROUP/HEALTHY_CONDUCTANCE_ARRAY";
static const char FLOW_GROUP_DAMAGED_FLOW_ARRAY_PATH[] = "/FLOW_GROUP/DAMAGED_FLOW_ARRAY";
static const char FLOW_GROUP_DAMAGED_CONDUCTANCE_ARRAY_PATH[] = "/FLOW_GROUP/DAMAGED_CONDUCTANCE_ARRAY";


static const char array_name_healthy_flow[] = "sum(healthy_flow * vessel_volume) / cell_volume";
static const char array_name_damaged_flow[] = "sum(damaged_flow * vessel_volume) / cell_volume";
static const char array_name_flow_change[] = "Change: sum(flow * vessel_volume) / cell_volume";

static const char array_name_heathly_flow_area[] = "Healthy flow * cross_section_area";
static const char array_name_damaged_flow_area[] = "Damaged flow * cross_section_area";
static const char array_name_flow_area_diff[] = "Change: flow * cross_section_area";

static const char array_name_radius_change[] = "Radius Change";

static const char array_name_average_flow_change[] = "Change: Average Flow per cell";

static const char array_name_max_flow_change[] = "Change: Maximum Flow per cell";
static const char array_name_average_healthy_flow[] = "Average Healthy Flow";
static const char array_name_average_damaged_flow[] = "Average Damaged Flow";

static const char array_name_flowin_edges[] = "Number of intersected edges without child edges";
static const char array_name_segment_count[] = "Number of intersected edges";
static const char array_name_octree_level[] = "Octree level";

static const char array_name_edges_healthy_radius[] = "Healthy radius";
static const char array_name_edges_damaged_radius[] = "Damaged radius";
static const char array_name_edges_radius_change[] = "Change: radius";
static const char array_name_edges_healthy_flow[] = "Healthy flow";
static const char array_name_edges_damaged_flow[] = "Damaged flow";
static const char array_name_edges_flow_change[] = "Change: flow";
static const char array_name_edges_flow_cross_section_change[] = "Change: flow* cross_section_area";


// Static mutex protecting write-access to shared node data
std::mutex vtkVascularOctree::node_data_map_mutex;


/*
 Traverse octree similar to Octree::traverse<CGAL::Orthtrees::Leaves_traversal>() but
 only include leaves of the subtree rooted at node `from`
*/
Node_range traverse_subtree_leaves(Node from) {
	auto traversal = Subtree_leaves_traversal();

	Node first = traversal.first(from);

	std::function<Node(Node)> next
		= [&](const Node& n) -> Node { return traversal.next(n); };

	return boost::make_iterator_range(CGAL::Traversal_iterator<Node>(first, next),
		CGAL::Traversal_iterator<Node>());
}

// -----------------------------------------------------------------------------
// Mark plugin modified when array selection changes.
void vtkVascularOctree::SelectionModifiedCallback(
	vtkObject* obj, unsigned long i, void* clientdata, void*)
{
	//auto self = static_cast<vtkVascularOctree*>(clientdata);
	//vtkDebugWithObjectMacro(obj, << "vtkVascularOctree::SelectionModifiedCallback(," << i << ",,)");
	static_cast<vtkVascularOctree*>(clientdata)->Modified();
}


// -----------------------------------------------------------------------------
// Constructor
// Fills the number of input and output objects.
// Initializes the members that require initialization.
vtkVascularOctree::vtkVascularOctree() : Cache()
{
	FileName = nullptr;
	FakePoint = nullptr;
	SubtreePoint = nullptr;
	SetNumberOfInputPorts(0);
	SetNumberOfOutputPorts(2);

	// Setup the selection callback to modify this object when an array
	// selection is changed.
	this->SelectionObserver->SetCallback(&vtkVascularOctree::SelectionModifiedCallback);
	this->SelectionObserver->SetClientData(this);
	this->PointDataArraySelection->AddObserver(vtkCommand::ModifiedEvent, this->SelectionObserver);
}

// -----------------------------------------------------------------------------
// Destructor
// Deletes the cache
vtkVascularOctree::~vtkVascularOctree()
{

	this->PointDataArraySelection->RemoveObserver(this->SelectionObserver);
	Cache.ResetFileCompletely();
}


// ----------------------------------------------------------------------------
void vtkVascularOctree::PrintSelf(std::ostream& os,
	vtkIndent indent)
{
	this->Superclass::PrintSelf(os, indent);
	os << "Filename:             " << FileName << std::endl;
	os << "Number of edges:      " << Cache.rows << std::endl;
	os << "Bucket size:          " << BucketSize << std::endl;
	os << "MinOctreeLevels:      " << MinOctreeLevels << std::endl;
	os << "Octree:               " << Cache.octree << std::endl;
	os << "Number of leaves:     " << Cache.number_of_leaves << std::endl;
	os << "ShouldReloadOctree:   " << (Cache.ShouldReloadOctree() ? "true" : "false") << std::endl;
	os << "ShouldReloadCells:    " << (Cache.ShouldReloadCells() ? "true" : "false") << std::endl;
}

// ------------------------------------------------------------------------------
int vtkVascularOctree::FillOutputPortInformation(int port,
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
// Verify file is readable and contains the expected geometric data; no pipeline extents/metadata calculated here
int vtkVascularOctree::RequestInformation(vtkInformation*,
	vtkInformationVector** inputVector,
	vtkInformationVector* outputVector)
{
	return CanReadFile(GetFileName());
}


void vtkVascularOctree::UpdateFileName(char* currentFileName)
{
	Cache.SetFileName(currentFileName);
}


//----------------------------------------------------------------------------
int vtkVascularOctree::CanReadFile(const char* name)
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
		return 0;
	}

	hid_t dset = H5Dopen2(file, GEOM_GROUP_GEOM_ARRAY_PATH, H5P_DEFAULT);
	if (dset < 0) {
		vtkErrorWithObjectMacro(this, << "File is hdf5 format but does not contain '" << GEOM_GROUP_GEOM_ARRAY_PATH << "'!");
		H5Fclose(file);
		return 0;
	}

	H5Dclose(dset);
	H5Fclose(file);

	return 1;
}



//----------------------------------------------------------------------------
void vtkVascularOctree::DisableAllScalarSelectionArrays()
{
	this->PointDataArraySelection->DisableAllArrays();
}

//----------------------------------------------------------------------------
void vtkVascularOctree::EnableAllScalarSelectionArrays()
{
	this->PointDataArraySelection->EnableAllArrays();
}

//----------------------------------------------------------------------------
int vtkVascularOctree::GetNumberOfScalarSelectionArrays()
{
	return this->PointDataArraySelection->GetNumberOfArrays();
}

//----------------------------------------------------------------------------
const char* vtkVascularOctree::GetScalarSelectionArrayName(int index)
{
	return this->PointDataArraySelection->GetArrayName(index);
}

//----------------------------------------------------------------------------
int vtkVascularOctree::GetScalarSelectionArrayStatus(const char* name)
{
	return this->PointDataArraySelection->ArrayIsEnabled(name);
}

//----------------------------------------------------------------------------
void vtkVascularOctree::SetScalarSelectionArrayStatus(const char* name, int status)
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


//----------------------------------------------------------------------------
// Main method that VTK calls to execute the filter when you press "Apply" in the ParaView Plugin
// * Read the dataset
// * Generate an octree
// * Compute intersections of segments with octree cells
// * Aggragate per-cell data from the intersecting segments
// * Generates a vtkUnstructuredGrid containing the octree
// * Generates a vtkPolyData containing the edges of the octree up to a certain level
int vtkVascularOctree::RequestData(vtkInformation* vtkNotUsed(request),
	vtkInformationVector** vtkNotUsed(inputVector),
	vtkInformationVector* outputVector) {
	vtkDebugWithObjectMacro(this, << "vtkVascularOctree::RequestData()");

	UserParameters p = this->CollectUserParameters();


	vtkDebugWithObjectMacro(this, << "Cache.ShouldReloadCells(): "
		<< (this->Cache.ShouldReloadCells() ? "true" : "false"));
	if (this->Cache.ShouldReloadCells()) {

		hid_t file = H5Fopen(p.filename, H5F_ACC_RDONLY, H5P_DEFAULT);

		this->LoadGeometryAndGenerateOctree(file, p);

		MapNodeIdToSegmentList octree_segments = this->RefineAndFillOctree(file, p);

		this->EnsureScalarsLoaded(file);

		this->ComputeIntersectionsAndAggregate(octree_segments, p);
		H5Fclose(file);
	}


	// If the user enabled filtering, then the intervals need to be added to the octree nodes for efficient filtering
	// This is done only when the user enables filtering, or whenever the octree has changed.
	if ((p.percentage_filter_enabled || p.scalar_filter_enabled) && this->Cache.node_min_max_map.size() == 0) {
		vtkDebugWithObjectMacro(this, << "Calculate min/max...");
		this->UpdateProgress(0.0);
		int leaf_counter = 0;
		auto tr = this->Cache.octree->traverse<CGAL::Orthtrees::Leaves_traversal>();

		std::for_each(tr.begin(), tr.end(), [&](Octree::Node& leaf) -> void {

			if (this->GetAbortExecute()) return;
			Octree::Node node = leaf;
			NodeData* nodeData = this->Cache.get_from_octree_cell(leaf).get();
			if (!nodeData) return;
			while (!node.is_null()) {
				auto minMax = this->Cache.get_cell_min_max(node).get();
				if (!minMax) {
					boost::shared_ptr<NodeMinMax> nodeMinMax(new NodeMinMax(nodeData));
					this->Cache.node_min_max_map.emplace(nodeId(node), nodeMinMax);
				}
				else {
					minMax->add(nodeData);
				}
				node = node.parent();
			}

			leaf_counter++;
			if (!(leaf_counter % 100)) {
				vtkDebugWithObjectMacro(this, << "Calculate min/max "
					<< (100.0 * static_cast<double>(leaf_counter) / static_cast<double>(this->Cache.number_of_leaves))
					<< " %");
				this->UpdateProgress(static_cast<double>(leaf_counter) / static_cast<double>(this->Cache.number_of_leaves));
			}

			});
		vtkDebugWithObjectMacro(this, << "Min/max Calculated!");
			}


	// Now data is converted to VTK structures for visualization
	vtkDebugWithObjectMacro(this, << "Generate cell data");
	this->UpdateProgress(0.0);
	this->ResetAndNameVtkArrays();

	std::unique_ptr<My_Octree_iterator> iterator(this->BuildIterator(p));
	this->AttachValuesToHexahedrons(iterator.get());


	this->AssembleUnstructuredGrid(outputVector);
	this->GenerateEdges(outputVector, p);

	this->EnsureArraySelectionInitialized();

	return 1;
	}


//----------------------------------------------------------------------------
// Put all the user parameters into a struct for easier passing
vtkVascularOctree::UserParameters vtkVascularOctree::CollectUserParameters() {
#if defined(USE_DOUBLE_PRECISION)
	vtkDebugWithObjectMacro(this, << "Using floating point precision: double");
#else
	vtkDebugWithObjectMacro(this, << "Using floating point precision: float");
#endif
	UserParameters p;
	p.scalar_range = this->GetScalarRange();
	p.scalar_filter_enabled = this->GetScalarFilterEnabled() > 0;
	p.scalar_filter_inverted = this->GetScalarFilterInverted() > 0;
	p.percentage_filter_enabled = this->GetPercentageFilterEnabled() > 0;

	p.subtree_filter_enabled = this->GetSubtreeEnabled() > 0;
	if (p.subtree_filter_enabled) {
		char* cs = this->GetSubtreePoint();
		if (cs) {
			p.subtree_filter_enabled = this->pointFromChars(cs, p.subtree_point);
		}
		else {
			p.subtree_filter_enabled = false;
		}
	}

	if (p.scalar_filter_enabled || p.percentage_filter_enabled) {
		vtkDebugWithObjectMacro(
			this,
			<< "ScalarRange: " << p.scalar_range[0] << " - " << p.scalar_range[1]
			<< (p.percentage_filter_enabled ? " %" : "")
			<< (p.scalar_filter_inverted ? " inverted" : ""));
	}

	p.maxOctreeLevelsToDisplay = std::max(0, this->GetMaxOctreeLevelsToDisplay());

	p.filename = this->GetFileName();
	vtkDebugWithObjectMacro(this, << "Cache.SetFileName( " << p.filename << " )");
	this->Cache.SetFileName(p.filename);

	p.bucketSize = this->GetBucketSize();
	p.bucketSize = p.bucketSize > 0 ? p.bucketSize : 1;
	vtkDebugWithObjectMacro(this, << "Cache.SetBucketSize( " << p.bucketSize << " )");
	this->Cache.SetBucketSize(p.bucketSize);

	p.minOctreeLevels = this->GetMinOctreeLevels();
	p.minOctreeLevels = p.minOctreeLevels > 1 ? p.minOctreeLevels : 1;
	vtkDebugWithObjectMacro(this, << "Cache.SetMinOctreeLevels( " << p.minOctreeLevels << " )");
	this->Cache.SetMinOctreeLevels(p.minOctreeLevels);

	p.showEdgesUntilLevel = this->GetShowEdgesLevel();
	p.showEdges = this->GetShowEdgesEnabled() > 0 && p.showEdgesUntilLevel > 0;
	vtkDebugWithObjectMacro(
		this,
		<< "Show edges: " << (p.showEdges ? "yes " : "no ")
		<< (p.showEdges ? this->GetShowEdgesLevel() : 0));

	return p;
}


//----------------------------------------------------------------------------
// Parse the fakePoint string from user input and add it to the cache
void vtkVascularOctree::fakePoint() {
	char* cs = GetFakePoint();
	if (!cs) {
		vtkDebugWithObjectMacro(this, << "fakePoint() unset");
		return;
	}

	Point p;
	bool isPoint = pointFromChars(cs, p);
	if (isPoint) {
		Cache.points.insert(p);
	}
	else {
		vtkDebugWithObjectMacro(this, << "Failed to parse fakePoint");
	}
}

//----------------------------------------------------------------------------
// Convert a string of the form "x,y,z" to a Point
bool vtkVascularOctree::pointFromChars(const char* cs, Point& point) {
	std::string str(cs);
	std::vector<std::string> results;

	boost::algorithm::split(results, str, boost::is_any_of(","));

	if (results.size() != 3) {
		vtkDebugWithObjectMacro(this, << "pointFromChars() #" << results.size());
		return false;
	}
	try {
		boost::algorithm::trim(results[0]);
		boost::algorithm::trim(results[1]);
		boost::algorithm::trim(results[2]);

		Real x = std::stof(results[0]);
		Real y = std::stof(results[1]);
		Real z = std::stof(results[2]);
		point = Point(x, y, z);
		return true;
	}
	catch (const std::invalid_argument& e) {
		vtkDebugWithObjectMacro(this, << "pointFromChars() Failed " << e.what());
		return false;
	}
}


//----------------------------------------------------------------------------
// Read the dimensions of a hdf5 array/space
void vtkVascularOctree::read_dimensions(hid_t file, hsize_t& rows, hsize_t& cols) {
	hsize_t dims[10];

	hid_t dset = H5Dopen2(file, GEOM_GROUP_GEOM_ARRAY_PATH, H5P_DEFAULT);
	hid_t space = H5Dget_space(dset);
	int ndims = H5Sget_simple_extent_dims(space, dims, NULL);

	rows = dims[0];
	cols = dims[1];

	H5Dclose(dset);
	H5Sclose(space);
}

//----------------------------------------------------------------------------
// Read the healthy flow from the hdf5 file
void vtkVascularOctree::read_healthy_flow(hid_t file) {
	const char* path = FLOW_GROUP_HEALTHY_FLOW_ARRAY_PATH;
	hid_t dset = H5Dopen2(file, path, H5P_DEFAULT);

	if (dset < 0) {
		path = FLOW_GROUP_HEALTHY_FLOW_ARRAY_PATH2;
		dset = H5Dopen2(file, path, H5P_DEFAULT);
	}

	if (dset < 0) {
		path = FLOW_GROUP_HEALTHY_CONDUCTANCE_ARRAY_PATH;
		dset = H5Dopen2(file, path, H5P_DEFAULT);
	}

	if (dset < 0) {
		vtkErrorWithObjectMacro(this, << "No healthy flow dataset found in any known path.");
		return;
	}

	hsize_t dims[10];
	hid_t space = H5Dget_space(dset);
	int ndims = H5Sget_simple_extent_dims(space, dims, NULL);
	hsize_t rows = dims[0];

	vtkDebugWithObjectMacro(this, << "HDF5 " << path << " dimensions:" << ndims);

	Cache.flow_healthy = (Real*)malloc(sizeof(Real) * rows);
	H5Dread(dset, HDF5_REAL_TYPE, H5S_ALL, space, H5P_DEFAULT, Cache.flow_healthy);
	H5Sclose(space);
	H5Dclose(dset);
}


//----------------------------------------------------------------------------
// Read the damaged flow from the hdf5 file
void vtkVascularOctree::read_damaged_flow(hid_t file) {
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

	vtkDebugWithObjectMacro(this, << "HDF5 " << path << " dimensions:" << ndims);

	Cache.flow_damaged = (Real*)malloc(sizeof(Real) * rows);
	H5Dread(dset, HDF5_REAL_TYPE, H5S_ALL, space, H5P_DEFAULT, Cache.flow_damaged);
	H5Sclose(space);
	H5Dclose(dset);
}

//----------------------------------------------------------------------------
// Read the damaged radius from the hdf5 file
void vtkVascularOctree::read_damaged_radii(hid_t file) {
	vtkDebugWithObjectMacro(this, << "Reading " << DAMAGE_GROUP_DAMAGED_RADII_ARRAY_PATH);
	vtkDebugWithObjectMacro(this, << "From " << file);
	hid_t dset = H5Dopen2(file, DAMAGE_GROUP_DAMAGED_RADII_ARRAY_PATH, H5P_DEFAULT);
	vtkDebugWithObjectMacro(this, << "dset" << dset);
	if (dset < 0) {
		vtkDebugWithObjectMacro(this, << "dset < 0");
		Cache.radii_damaged = nullptr;
		return;
	}
	vtkDebugWithObjectMacro(this, << "dset >= 0");

	hsize_t dims[10];
	hid_t space = H5Dget_space(dset);
	int ndims = H5Sget_simple_extent_dims(space, dims, NULL);
	hsize_t rows = dims[0];

	vtkDebugWithObjectMacro(this, << "HDF5 " << DAMAGE_GROUP_DAMAGED_RADII_ARRAY_PATH << " dimensions:" << ndims);

	Cache.radii_damaged = (Real*)malloc(sizeof(Real) * rows);
	H5Dread(dset, HDF5_REAL_TYPE, H5S_ALL, space, H5P_DEFAULT, Cache.radii_damaged);
	H5Sclose(space);
	H5Dclose(dset);
}

//----------------------------------------------------------------------------
// Read the geometry of the vascular network from the hdf5 file
void vtkVascularOctree::read_geometry(hid_t file) {
	hsize_t dims[10];


	hid_t dset = H5Dopen2(file, GEOM_GROUP_GEOM_ARRAY_PATH, H5P_DEFAULT);
	hid_t space = H5Dget_space(dset);
	int ndims = H5Sget_simple_extent_dims(space, dims, NULL);

	vtkDebugWithObjectMacro(this, << "HDF5 " << GEOM_GROUP_GEOM_ARRAY_PATH << " dimensions:" << ndims);

	hsize_t rows = dims[0];
	hsize_t cols = dims[1];
	Cache.rows = rows;

	//H5Dread(dset, HDF5_REAL_TYPE, H5S_ALL, space, H5P_DEFAULT, matrix); // Read all values at once

	// Read geometry in large row chunks to limit memory use and keep UI responsive.
	// Adjust row_chunk_size if memory/IO characteristics change.

	Cache.points.reserve(rows / 2 > 5000000 ? 5000000 : rows / 2);

	auto vertex_point_map = MapVertexToPoint();
	vertex_point_map.reserve(rows / 2 > 5000000 ? 5000000 : rows / 2);

	Real x0, y0, z0, x1, y1, z1;
	Point p0, p1;
	Vertex v;

	hsize_t row_chunk_size = 7000000;
	hsize_t row_chunk_count = ceil((Real)rows / row_chunk_size);
	hsize_t offset[2] = { 0 ,0 };
	hsize_t count[2] = { rows, cols };
	hsize_t filespace = H5Dget_space(dset);
	hsize_t bufferspace = H5Screate_simple(2, count, NULL);
	hsize_t buffer_start[2] = { 0,0 };
	Real* buffer = (Real*)malloc(sizeof(Real) * row_chunk_size * cols);

	if (!Cache.radius) {
		Cache.radius = (Real*)malloc(sizeof(Real) * rows);
	}

	vtkDebugWithObjectMacro(this, << "Create Segments from points.... ");

	SetProgressText("Create Segments from points");
	UpdateProgress(0.0);

	hsize_t j = 0;
	for (hsize_t row_chunk_index = 0; row_chunk_index < row_chunk_count; ++row_chunk_index) {
		count[0] = row_chunk_index == row_chunk_count - 1 ? rows - (row_chunk_index * row_chunk_size) : row_chunk_size;
		offset[0] = row_chunk_index * row_chunk_size;
		vtkDebugWithObjectMacro(this, << "Reading rows " << offset[0] << " - " << (offset[0] + count[0]) << " " << ((((Real)offset[0] / rows) * 100.0)) << "% ..");
		H5Sselect_hyperslab(filespace, H5S_SELECT_SET, offset, NULL, count, NULL);
		H5Sselect_hyperslab(bufferspace, H5S_SELECT_SET, buffer_start, NULL, count, NULL);
		H5Dread(dset, H5_NATIVE_REAL, bufferspace, filespace, H5P_DEFAULT, buffer);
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
			vtkDebugWithObjectMacro(this, << "Clearing points map");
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


	vtkDebugWithObjectMacro(this, << "Reading geometry finished!");
	vtkDebugWithObjectMacro(this, << "Found " << Cache.points.number_of_points() << " points");
	vtkDebugWithObjectMacro(this, << "Found " << Cache.segments.size() << " edges");

	vertex_point_map.clear();

	free(buffer);
	H5Dclose(dset);
	H5Sclose(space);
	H5Sclose(bufferspace);
	H5Sclose(filespace);
}


//----------------------------------------------------------------------------
// Load the geometry from HDF5 and generate the octree
void vtkVascularOctree::LoadGeometryAndGenerateOctree(hid_t file, UserParameters& p) {
	vtkDebugWithObjectMacro(this, << "Cache.ShouldReloadOctree()): "
		<< (this->Cache.ShouldReloadOctree() ? "true" : "false"));
	if (!this->Cache.ShouldReloadOctree()) return;

	auto start_time = std::chrono::steady_clock::now();
	this->read_geometry(file);
	auto end_time = std::chrono::steady_clock::now();
	auto seconds = std::chrono::duration_cast<std::chrono::seconds>(end_time - start_time).count();
	if (seconds < 3) {
		vtkWarningWithObjectMacro(this, << "[time] Read geometry in "
			<< std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count()
			<< " ms");
	}
	else {
		vtkWarningWithObjectMacro(this, << "[time] Read geometry in " << seconds << " seconds");
	}

	if (this->GetBucketSize() == 0) {
		// If BucketSize unset by user (0), pick: rows / 1000.
		p.bucketSize = static_cast<int>(this->Cache.rows / 1000);
		p.bucketSize = p.bucketSize > 0 ? p.bucketSize : 1;
		this->SetBucketSize(p.bucketSize);
		this->Cache.SetBucketSize(p.bucketSize);
		vtkDebugWithObjectMacro(this, << "Bucket size set to " << p.bucketSize);
	}

	this->UpdateProgress(0.5);
	this->SetProgressText("Create octree");
	this->Cache.octree = new Octree(this->Cache.points, this->Cache.points.point_map());
	vtkDebugWithObjectMacro(this, << "Octree created!");
}

//----------------------------------------------------------------------------
// Custom split predicate for Octree subdivision.
// Splits nodes while the bucket size is exceeded but
// always split until the minimum number of levels is reached.
// Copied from CGAL::Orthtrees::Maximum_depth_and_maximum_number_of_inliers in Split_predicates.h, only changed "and" to "or"
class Minimum_depth_or_maximum_number_of_inliers {
	std::size_t m_min_depth;
	std::size_t m_bucket_size;

public:
	Minimum_depth_or_maximum_number_of_inliers(std::size_t min_depth,
		std::size_t bucket_size)
		: m_min_depth(min_depth), m_bucket_size(bucket_size) {
	}

	template <typename Node>
	bool operator()(const Node& n) const {
		const std::size_t num_points = n.size();
		const std::size_t depth = n.depth();
		return (depth < m_min_depth) || (num_points > m_bucket_size);
	}
};

//----------------------------------------------------------------------------
// If necessary, refine the octree, then sort the blood vessels into the octree cells
MapNodeIdToSegmentList vtkVascularOctree::RefineAndFillOctree(hid_t file, UserParameters& p) {

	vtkDebugWithObjectMacro(this, << "Octree depth:" << this->Cache.octree->depth());
	vtkDebugWithObjectMacro(this, << "Refining Octree...");
	vtkDebugWithObjectMacro(this, << "	to bucket size: " << p.bucketSize);
	vtkDebugWithObjectMacro(this, << "	to minimum depth: " << p.minOctreeLevels);
	this->SetProgressText((std::string("Refine octree to bucket size ") + std::to_string(p.bucketSize)).c_str());
	this->UpdateProgress(0.0);

	auto start_time = std::chrono::steady_clock::now();
	if (p.minOctreeLevels > 1) {
		// Using split predicate with level and bucket size to ensure minimum depth is reached
		this->Cache.octree->refine(Minimum_depth_or_maximum_number_of_inliers(p.minOctreeLevels, p.bucketSize));
	}
	else {
		// Using split predicate with only bucket size
		this->Cache.octree->refine(CGAL::Orthtrees::Maximum_number_of_inliers(p.bucketSize));
	}
	vtkDebugWithObjectMacro(this, << "Octree refined, new depth: " << this->Cache.octree->depth());


	this->SetProgressText("Sort edges into octree");
	this->UpdateProgress(0.01);
	vtkDebugWithObjectMacro(this, << "Sort edges into octree");
	auto octree_segments = MapNodeIdToSegmentList();

	Real seg_bbox_xmin, seg_bbox_xmax, seg_bbox_ymin, seg_bbox_ymax, seg_bbox_zmin, seg_bbox_zmax;
	Bbox seg_bbox, node_bbox;

	int i = 0;
	for (auto iter = this->Cache.segments.begin(); iter != this->Cache.segments.end(); ++iter) {
		seg_bbox = iter->bbox();
		seg_bbox_xmin = seg_bbox.xmin();
		seg_bbox_xmax = seg_bbox.xmax();
		seg_bbox_ymin = seg_bbox.ymin();
		seg_bbox_ymax = seg_bbox.ymax();
		seg_bbox_zmin = seg_bbox.zmin();
		seg_bbox_zmax = seg_bbox.zmax();

		Node node = this->Cache.octree->locate(iter->point(0));
		node_bbox = this->Cache.octree->bbox(node);

		while (seg_bbox_xmin < node_bbox.xmin() || seg_bbox_xmax > node_bbox.xmax() ||
			seg_bbox_ymin < node_bbox.ymin() || seg_bbox_ymax > node_bbox.ymax() ||
			seg_bbox_zmin < node_bbox.zmin() || seg_bbox_zmax > node_bbox.zmax()) {
			node = node.parent();
			node_bbox = this->Cache.octree->bbox(node);
		}
		add_to_octree_cell(&octree_segments, node, &(*iter));

		if (!(++i % 100000)) {
			this->UpdateProgress(static_cast<double>(i) / static_cast<double>(this->Cache.segments.size()));
			vtkDebugWithObjectMacro(this, << "Sort edges into octree "
				<< (100.0 * static_cast<double>(i) / static_cast<double>(this->Cache.segments.size()))
				<< " %");
			if (this->GetAbortExecute()) return {};
		}
	}

	auto end_time = std::chrono::steady_clock::now();
	auto seconds = std::chrono::duration_cast<std::chrono::seconds>(end_time - start_time).count();
	if (seconds < 3) {
		vtkWarningWithObjectMacro(this, << "[time] Octree refined in "
			<< std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count()
			<< " ms");
	}
	else {
		vtkWarningWithObjectMacro(this, << "[time] Octree refined in " << seconds << " seconds");
	}
	return octree_segments;
}

//----------------------------------------------------------------------------
// Reset and name all vtk arrays
void vtkVascularOctree::EnsureScalarsLoaded(hid_t file) {
	this->UpdateProgress(0.0);
	this->SetProgressText("Read flow values");
	if (!this->Cache.flow_healthy) {
		vtkDebugWithObjectMacro(this, << "Read flow values from HDF5");
		this->read_healthy_flow(file);
	}
	this->SetProgressText("Read damaged flow values");
	if (!this->Cache.flow_damaged) {
		vtkDebugWithObjectMacro(this, << "Read damaged flow values from HDF5");
		this->read_damaged_flow(file);
	}
	if (this->Cache.flow_damaged == nullptr) {
		vtkErrorWithObjectMacro(this, << "This file has no damaged flow, using healthy flow!");
		this->Cache.flow_damaged = (Real*)malloc(sizeof(Real) * this->Cache.rows);
		memcpy(this->Cache.flow_damaged, this->Cache.flow_healthy, sizeof(Real) * this->Cache.rows);
	}
	if (!this->Cache.radii_damaged) {
		vtkDebugWithObjectMacro(this, << "Read damaged radii values from HDF5");
		this->read_damaged_radii(file);
	}
	if (this->Cache.radii_damaged == nullptr) {
		vtkErrorWithObjectMacro(this, << "This file has no damaged radii, using healthy radii!");
		this->Cache.radii_damaged = (Real*)malloc(sizeof(Real) * this->Cache.rows);
		memcpy(this->Cache.radii_damaged, this->Cache.radius, sizeof(Real) * this->Cache.rows);
	}
}

//----------------------------------------------------------------------------
// Build a hash map from Segment* to its index in the Cache.segments vector
void vtkVascularOctree::BuildSegmentIndexMap(std::unordered_map<Segment*, size_t>& segment_index_map) {
	this->SetProgressText("Create hash map for flow values");
	vtkDebugWithObjectMacro(this, << "Create hash map for flow values");
	size_t index = 0;
	for (auto iter = this->Cache.segments.begin(); iter != this->Cache.segments.end(); ++iter) {
		segment_index_map[&(*iter)] = index++;
	}
}

//----------------------------------------------------------------------------
// Computes the intersections between octree cells and segments, aggregates the scalar values of the intersecting segments in each octree cell
void vtkVascularOctree::ComputeIntersectionsAndAggregate(const MapNodeIdToSegmentList& octree_segments,
	const UserParameters& p) {


	this->SetProgressText("Create hash map for flow values");
	vtkDebugWithObjectMacro(this, << "Create hash map for flow values");
	std::unordered_map<Segment*, size_t> segment_index_map;
	this->BuildSegmentIndexMap(segment_index_map);

	this->SetProgressText("Traverse octree and calculate intersections...");
	if (this->Cache.number_of_leaves < 0) {
		auto iter = this->Cache.octree->traverse<CGAL::Orthtrees::Leaves_traversal>();
		this->Cache.number_of_leaves = std::distance(iter.begin(), iter.end());
	}
	if (this->Cache.number_of_leaves < 65) {
		vtkDebugWithObjectMacro(this, << "Bucket size '" << p.bucketSize
			<< "' is too small resulting in only "
			<< this->Cache.number_of_leaves << " octree leaves");
	}
	else {
		vtkDebugWithObjectMacro(this, << "#Leaves: " << this->Cache.number_of_leaves);
	}

	this->SetProgressText((std::string("Traverse octree and calculate intersections... #")
		+ std::to_string(this->Cache.number_of_leaves)).c_str());
	this->UpdateProgress(0.0);

	int leaf_counter = 0;
	auto start_time = std::chrono::steady_clock::now();
	auto tr = this->Cache.octree->traverse<CGAL::Orthtrees::Leaves_traversal>();

#if __has_include(<execution>)
	vtkDebugWithObjectMacro(this, << "Using parallelization with std::execution::par_unseq");
	std::for_each(std::execution::par_unseq, tr.begin(), tr.end(), [&](Octree::Node& leaf) -> void {
#else
	vtkErrorWithObjectMacro(this, << "Using NO parallelization, try a newer compiler that support C++17 and has the header <execution> from c++stdlib");
	std::for_each(tr.begin(), tr.end(), [&](Octree::Node& leaf) -> void {
#endif
		if (this->GetAbortExecute()) {
			return;
		}

		int segment_counter = 0;
		Real total_healthy_flow = 0.0;
		Real total_damaged_flow = 0.0;
		Real total_healthy_flow_area = 0.0;
		Real total_damaged_flow_area = 0.0;
		Real radius_healthy_total = 0.0;
		Real radius_damaged_total = 0.0;

		Real sum_raw_healthy_flow = 0.0;
		Real sum_raw_damaged_flow = 0.0;

		Real max_healthy_flow = 0.0;
		Real max_damaged_flow = 0.0;

		Real flow_healthy = 0.0;
		Real flow_damaged = 0.0;

		std::list<const std::list<Segment*>*> interesting_segments;
		std::list<IntersectionData*> intersectionDataList = std::list<IntersectionData*>();

		Real r, r_damaged, len, segment_area_healthy, segment_area_damaged;
		Real contained_length;
		size_t segment_index;

		int flowin_segment_counter = 0;

		CGAL::Bbox_3 bbox = this->Cache.octree->bbox(leaf);

		const std::list<Segment*>* contained_segments = get_from_octree_cell(&octree_segments, leaf);
		if (contained_segments) {
			for (auto segment = contained_segments->begin(); segment != contained_segments->end(); ++segment) {
				segment_index = segment_index_map[*segment];
				r = this->Cache.radius[segment_index];
				r_damaged = this->Cache.radii_damaged[segment_index];
				radius_healthy_total += r;
				radius_damaged_total += r_damaged;

				flow_healthy = this->Cache.flow_healthy[segment_index];
				flow_damaged = this->Cache.flow_damaged[segment_index];

				len = segment_length_p(*segment);
				sum_raw_healthy_flow += flow_healthy;
				sum_raw_damaged_flow += flow_damaged;

				intersectionDataList.push_back(new IntersectionData{ segment_index, len, r });
				segment_counter++;
			}
		}

		interesting_segments.clear();
		Node parent = leaf.parent();
		while (!parent.is_null()) {
			auto new_segment_list = get_from_octree_cell(&octree_segments, parent);
			if (new_segment_list) interesting_segments.push_back(new_segment_list);
			parent = parent.parent();
		}

		for (auto interesting_segments_iter = interesting_segments.begin();
			interesting_segments_iter != interesting_segments.end(); ++interesting_segments_iter) {
			for (auto segment = (*interesting_segments_iter)->begin();
				segment != (*interesting_segments_iter)->end(); ++segment) {
				auto intersection = CGAL::intersection(**segment, bbox);
				if (!intersection) continue;

				segment_index = segment_index_map[*segment];
				r = this->Cache.radius[segment_index];
				r_damaged = this->Cache.radii_damaged[segment_index];
				flow_healthy = this->Cache.flow_healthy[segment_index];
				flow_damaged = this->Cache.flow_damaged[segment_index];

				if (const Segment* partial_segment = boost::get<Segment>(&*intersection)) {
					segment_counter++;
					contained_length = segment_length_p(partial_segment);
					intersectionDataList.push_back(new IntersectionData{ segment_index, contained_length, r });

					auto p0 = (*segment)->point(0);
					auto p1 = (*segment)->point(1);
					if (p0.x() <= bbox.xmin() || p0.x() >= bbox.xmax() || p0.y() <= bbox.ymin() || p0.y() >= bbox.ymax() ||
						p0.z() <= bbox.zmin() || p0.z() >= bbox.zmax() || p1.x() <= bbox.xmin() || p1.x() >= bbox.xmax() ||
						p1.y() <= bbox.ymin() || p1.y() >= bbox.ymax() || p1.z() <= bbox.zmin() || p1.z() >= bbox.zmax()) {
						flowin_segment_counter++;
						sum_raw_healthy_flow += flow_healthy;
						sum_raw_damaged_flow += flow_damaged;
						radius_healthy_total += r;
						radius_damaged_total += r_damaged;
						segment_area_healthy = boost::math::constants::pi<Real>() * r * r;
						segment_area_damaged = boost::math::constants::pi<Real>() * r_damaged * r_damaged;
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
					CGAL::Point_3 segment_point_1 = (*segment)->max();
					if (*p == segment_point_1) {
						flowin_segment_counter++;
						sum_raw_healthy_flow += flow_healthy;
						sum_raw_damaged_flow += this->Cache.flow_damaged[segment_index];
						segment_area_healthy = boost::math::constants::pi<Real>() * r * r;
						segment_area_damaged = boost::math::constants::pi<Real>() * r_damaged * r_damaged;
						total_healthy_flow_area += flow_healthy * segment_area_healthy;
						total_damaged_flow_area += flow_damaged * segment_area_damaged;
						max_healthy_flow = std::max(max_healthy_flow, flow_healthy);
						max_damaged_flow = std::max(max_damaged_flow, flow_damaged);
					}
				}
			}
		}

		if (segment_counter == 0) {
			return;
		}

		if (contained_segments && flowin_segment_counter == 0) {
			Real max_length = -1;
			Segment* max_segment = nullptr;
			for (auto segment = contained_segments->begin(); segment != contained_segments->end(); ++segment) {
				len = segment_length_p(*segment);
				if (len > max_length) { max_length = len; max_segment = *segment; }
			}
			flowin_segment_counter++;
			Real contained_length_local = segment_length_p(max_segment);
			size_t segment_index_local = segment_index_map[max_segment];
			Real r_local = this->Cache.radius[segment_index_local];
			Real r_damaged_local = this->Cache.radii_damaged[segment_index_local];
			Real flow_healthy_local = this->Cache.flow_healthy[segment_index_local];
			Real flow_damaged_local = this->Cache.flow_damaged[segment_index_local];
			sum_raw_healthy_flow += flow_healthy_local;
			sum_raw_damaged_flow += flow_damaged_local;
			Real segment_area_healthy_local = boost::math::constants::pi<Real>() * r_local * r_local;
			Real segment_area_damaged_local = boost::math::constants::pi<Real>() * r_damaged_local * r_damaged_local;
			total_healthy_flow_area += flow_healthy_local * segment_area_healthy_local;
			total_damaged_flow_area += flow_damaged_local * segment_area_damaged_local;
			total_healthy_flow += flow_healthy_local * segment_area_healthy_local * contained_length_local;
			total_damaged_flow += flow_damaged_local * segment_area_damaged_local * contained_length_local;
			max_healthy_flow = std::max(max_healthy_flow, flow_healthy_local);
			max_damaged_flow = std::max(max_damaged_flow, flow_damaged_local);
		}

		Real cell_volume = volume_bbox(bbox);
		Real cell_healthy_flow = segment_counter > 0 ? total_healthy_flow / cell_volume : 0;
		Real cell_damaged_flow = segment_counter > 0 ? total_damaged_flow / cell_volume : 0;
		boost::shared_ptr<NodeData> nodeData(new NodeData(cell_healthy_flow, cell_damaged_flow, &intersectionDataList));
		nodeData->healthy_flow_area = total_healthy_flow_area;
		nodeData->damaged_flow_area = total_damaged_flow_area;
		nodeData->radius_change = (radius_damaged_total + radius_healthy_total) > 0
			? 2 * (radius_damaged_total - radius_healthy_total) / (radius_damaged_total + radius_healthy_total)
			: 0;
		nodeData->average_healthy_flow = segment_counter > 0 ? sum_raw_healthy_flow / segment_counter : 0;
		nodeData->average_damaged_flow = segment_counter > 0 ? sum_raw_damaged_flow / segment_counter : 0;
		nodeData->max_healthy_flow = max_healthy_flow;
		nodeData->max_damaged_flow = max_damaged_flow;
		nodeData->inflow_edges_count = flowin_segment_counter;

		std::lock_guard<std::mutex> guard(vtkVascularOctree::node_data_map_mutex);
		this->Cache.node_data_map.emplace(nodeId(leaf), nodeData);
		leaf_counter++;
		if (!(leaf_counter % 100)) {
			vtkDebugWithObjectMacro(this, << "Calculate intersections "
				<< (100.0 * static_cast<double>(leaf_counter) / static_cast<double>(this->Cache.number_of_leaves))
				<< " %");
			this->UpdateProgress(static_cast<double>(leaf_counter) / static_cast<double>(this->Cache.number_of_leaves));
		}
		});

	auto end_time = std::chrono::steady_clock::now();
	auto seconds = std::chrono::duration_cast<std::chrono::seconds>(end_time - start_time).count();
	if (seconds < 3) {
		vtkWarningWithObjectMacro(this, << "[time] Intersections calculated! in "
			<< std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count()
			<< " ms");
	}
	else {
		vtkWarningWithObjectMacro(this, << "[time] Intersections calculated! in " << seconds << " seconds");
	}

	this->Cache.SetCacheFilled();
}

//----------------------------------------------------------------------------
// Reset and name all VTK arrays
void vtkVascularOctree::ResetAndNameVtkArrays() {
	this->all_cells->Reset();
	this->all_vtk_points->Reset();
	this->healthy_flow_cell_array->Reset();
	this->damaged_flow_cell_array->Reset();
	this->changed_flow_cell_array->Reset();
	this->segment_count_cell_array->Reset();
	this->depth_cell_array->Reset();
	this->healthy_flow_area_array->Reset();
	this->damaged_flow_area_array->Reset();
	this->flow_area_diff_array->Reset();
	this->radius_change_array->Reset();
	this->average_flow_change_array->Reset();
	this->max_flow_change_array->Reset();
	this->average_healthy_flow_array->Reset();
	this->average_damaged_flow_array->Reset();
	this->flowin_edges_count_array->Reset();

	this->healthy_flow_cell_array->SetName(array_name_healthy_flow);
	this->damaged_flow_cell_array->SetName(array_name_damaged_flow);
	this->changed_flow_cell_array->SetName(array_name_flow_change);
	this->segment_count_cell_array->SetName(array_name_segment_count);
	this->depth_cell_array->SetName(array_name_octree_level);
	this->healthy_flow_area_array->SetName(array_name_heathly_flow_area);
	this->damaged_flow_area_array->SetName(array_name_damaged_flow_area);
	this->flow_area_diff_array->SetName(array_name_flow_area_diff);
	this->radius_change_array->SetName(array_name_radius_change);
	this->average_flow_change_array->SetName(array_name_average_flow_change);
	this->max_flow_change_array->SetName(array_name_max_flow_change);
	this->average_healthy_flow_array->SetName(array_name_average_healthy_flow);
	this->average_damaged_flow_array->SetName(array_name_average_damaged_flow);
	this->flowin_edges_count_array->SetName(array_name_flowin_edges);
}


//----------------------------------------------------------------------------
// Create an iterator to traverse the octree based on user parameters
My_Octree_iterator* vtkVascularOctree::BuildIterator(const UserParameters & p) {
	if (p.maxOctreeLevelsToDisplay > 0) {
		return new Full_Level_iterator(p.maxOctreeLevelsToDisplay, this->Cache.octree->root());
	}

	if (p.percentage_filter_enabled || p.scalar_filter_enabled) {
		std::function<bool(const Node& node)> condition = [&](const Node&) { return true; };

		Real selected_min = p.scalar_range[0];
		Real selected_max = p.scalar_range[1];

		if (p.percentage_filter_enabled) {
			NodeMinMax* rootMinMax = this->Cache.get_cell_min_max(this->Cache.octree->root()).get();
			if (!p.scalar_filter_inverted) {
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_healthy_flow))         condition = MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, healthy_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_damaged_flow))    condition = MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, damaged_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_heathly_flow_area)) condition = MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, healthy_flow_area);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_damaged_flow_area)) condition = MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, damaged_flow_area);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_radius_change))   condition = MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, radius_change);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_healthy_flow)) condition = MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, average_healthy_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_damaged_flow)) condition = MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, average_damaged_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flow_change))     condition = MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, flow_change);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flowin_edges))    condition = MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, inflow_edges_count);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_octree_level)) {
					condition = [&](const Node& node) -> bool {
						Real d = static_cast<Real>(node.depth());
						Real total = static_cast<Real>(this->Cache.octree->depth());
						if (total <= 0) return true;
						Real pcent = d * 100 / total;
						return node.is_leaf() ? (pcent >= selected_min && pcent <= selected_max) : true;
						};
				}
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flow_area_diff))  condition = MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, area_diff);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_flow_change)) condition = MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, avg_flow_change);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_max_flow_change)) condition = MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, max_flow_change);
			}
			else {
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_healthy_flow))         condition = INV_MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, healthy_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_damaged_flow))    condition = INV_MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, damaged_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_heathly_flow_area)) condition = INV_MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, healthy_flow_area);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_damaged_flow_area)) condition = INV_MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, damaged_flow_area);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_radius_change))   condition = INV_MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, radius_change);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_healthy_flow)) condition = INV_MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, average_healthy_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_damaged_flow)) condition = INV_MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, average_damaged_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flow_change))     condition = INV_MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, flow_change);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flowin_edges))    condition = INV_MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, inflow_edges_count);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_octree_level)) {
					condition = [&](const Node& node) -> bool {
						Real d = static_cast<Real>(node.depth());
						Real total = static_cast<Real>(this->Cache.octree->depth());
						if (total <= 0) return true;
						Real pcent = d * 100 / total;
						return node.is_leaf() ? (pcent < selected_min || pcent > selected_max) : true;
						};
				}
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flow_area_diff))  condition = INV_MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, area_diff);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_flow_change)) condition = INV_MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, avg_flow_change);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_max_flow_change)) condition = INV_MIN_MAX_PERCENT(node, rootMinMax, selected_min, selected_max, max_flow_change);
			}
		}
		else {
			if (!p.scalar_filter_inverted) {
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_healthy_flow))         condition = MIN_MAX_INTERVAL(node, selected_min, selected_max, healthy_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_damaged_flow))    condition = MIN_MAX_INTERVAL(node, selected_min, selected_max, damaged_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_heathly_flow_area)) condition = MIN_MAX_INTERVAL(node, selected_min, selected_max, healthy_flow_area);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_damaged_flow_area)) condition = MIN_MAX_INTERVAL(node, selected_min, selected_max, damaged_flow_area);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_radius_change))   condition = MIN_MAX_INTERVAL(node, selected_min, selected_max, radius_change);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_healthy_flow)) condition = MIN_MAX_INTERVAL(node, selected_min, selected_max, average_healthy_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_damaged_flow)) condition = MIN_MAX_INTERVAL(node, selected_min, selected_max, average_damaged_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flow_change))     condition = MIN_MAX_INTERVAL(node, selected_min, selected_max, flow_change);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flowin_edges))    condition = MIN_MAX_INTERVAL(node, selected_min, selected_max, inflow_edges_count);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_octree_level)) {
					condition = [&](const Node& node) -> bool {
						int d = node.depth();
						return node.is_leaf() ? (d >= selected_min && d <= selected_max) : true;
						};
				}
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flow_area_diff))  condition = MIN_MAX_INTERVAL(node, selected_min, selected_max, area_diff);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_flow_change)) condition = MIN_MAX_INTERVAL(node, selected_min, selected_max, avg_flow_change);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_max_flow_change)) condition = MIN_MAX_INTERVAL(node, selected_min, selected_max, max_flow_change);
			}
			else {
				if (this->PointDataArraySelection->ArrayIsEnabled(array_name_healthy_flow))         condition = INV_MIN_MAX_INTERVAL(node, selected_min, selected_max, healthy_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_damaged_flow))    condition = INV_MIN_MAX_INTERVAL(node, selected_min, selected_max, damaged_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_heathly_flow_area)) condition = INV_MIN_MAX_INTERVAL(node, selected_min, selected_max, healthy_flow_area);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_damaged_flow_area)) condition = INV_MIN_MAX_INTERVAL(node, selected_min, selected_max, damaged_flow_area);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_radius_change))   condition = INV_MIN_MAX_INTERVAL(node, selected_min, selected_max, radius_change);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_healthy_flow)) condition = INV_MIN_MAX_INTERVAL(node, selected_min, selected_max, average_healthy_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_damaged_flow)) condition = INV_MIN_MAX_INTERVAL(node, selected_min, selected_max, average_damaged_flow);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flow_change))     condition = INV_MIN_MAX_INTERVAL(node, selected_min, selected_max, flow_change);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flowin_edges))    condition = INV_MIN_MAX_INTERVAL(node, selected_min, selected_max, inflow_edges_count);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_octree_level)) {
					condition = [&](const Node& node) -> bool {
						int d = node.depth();
						return node.is_leaf() ? (d < selected_min || d > selected_max) : true;
						};
				}
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_flow_area_diff))  condition = INV_MIN_MAX_INTERVAL(node, selected_min, selected_max, area_diff);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_average_flow_change)) condition = INV_MIN_MAX_INTERVAL(node, selected_min, selected_max, avg_flow_change);
				else if (this->PointDataArraySelection->ArrayIsEnabled(array_name_max_flow_change)) condition = INV_MIN_MAX_INTERVAL(node, selected_min, selected_max, max_flow_change);
			}
		}

		return new Min_max_iterator(this->Cache.octree->root(), condition);
	}

	if (p.subtree_filter_enabled) {
		vtkDebugWithObjectMacro(this, << "Using Subtree_iterator");
		return new Subtree_iterator(this->Cache.octree, p.subtree_point, this->GetSubtreeLevel());
	}

	return new Leaves_iterator(this->Cache.octree);
}


//----------------------------------------------------------------------------
// Traverse the octree and create vtk hexahedrons for each octree cell that passed the filter, attach the aggregated scalar values to the vtk hexahedrons
void vtkVascularOctree::AttachValuesToHexahedrons(My_Octree_iterator * iterator) {
	CGAL::Bbox_3 bbox;
	int leaf_counter = 0;
	NodeData* nodeData = nullptr;
	bool deleteNodeData = false;

	for (Node node = iterator->next(); !node.is_null(); node = iterator->next()) {
		leaf_counter++;
		if (!node.is_leaf()) {
			deleteNodeData = true;
			nodeData = new NodeData();

			Real damaged_flow_sum = 0.0, healthy_flow_sum = 0.0;
			Real healthy_flow_area_sum = 0.0, damaged_flow_area_sum = 0.0;
			Real radius_change_sum = 0.0, average_healthy_flow_sum = 0.0, average_damaged_flow_sum = 0.0;
			Real max_healthy_flow_sum = 0.0, max_damaged_flow_sum = 0.0, inflow_edges_count_sum = 0.0;

			int node_counter = 0; size_t seg_counter = 0;
			for (Octree::Node subNode : traverse_subtree_leaves(node)) {
				NodeData* subNodeData = this->Cache.get_from_octree_cell(subNode).get();
				if (!subNodeData) continue;
				healthy_flow_sum += subNodeData->healthy_flow;
				damaged_flow_sum += subNodeData->damaged_flow;
				healthy_flow_area_sum += subNodeData->healthy_flow_area;
				damaged_flow_area_sum += subNodeData->damaged_flow_area;
				radius_change_sum += subNodeData->radius_change;
				average_healthy_flow_sum += subNodeData->average_healthy_flow;
				average_damaged_flow_sum += subNodeData->average_damaged_flow;
				max_healthy_flow_sum += subNodeData->max_healthy_flow;
				max_damaged_flow_sum += subNodeData->max_damaged_flow;
				inflow_edges_count_sum += subNodeData->InvolvedEdgesSize();
				seg_counter += subNodeData->InvolvedEdgesSize();
				node_counter++;
			}
			if (node_counter > 0) {
				nodeData->healthy_flow = healthy_flow_sum / node_counter;
				nodeData->damaged_flow = damaged_flow_sum / node_counter;
				nodeData->healthy_flow_area = healthy_flow_area_sum / node_counter;
				nodeData->damaged_flow_area = damaged_flow_area_sum / node_counter;
				nodeData->radius_change = radius_change_sum / node_counter;
				nodeData->average_healthy_flow = average_healthy_flow_sum / node_counter;
				nodeData->average_damaged_flow = average_damaged_flow_sum / node_counter;
				nodeData->max_healthy_flow = max_healthy_flow_sum / node_counter;
				nodeData->max_damaged_flow = max_damaged_flow_sum / node_counter;
				nodeData->inflow_edges_count = inflow_edges_count_sum / node_counter;
				nodeData->SetInvolvedEdgesSize(seg_counter / node_counter);
			}
			else {
				nodeData->SetInvolvedEdgesSize(0);
			}
		}
		else {
			nodeData = this->Cache.get_from_octree_cell(node).get();
			deleteNodeData = false;
		}

		if (!nodeData) continue;
		if (nodeData->InvolvedEdgesSize() == 0) {
			vtkDebugWithObjectMacro(this, << "Skip nodes that don't have any edges inside of them");
			continue;
		}
		if (!(leaf_counter % 100)) {
			this->UpdateProgress(static_cast<double>(nodeData->InvolvedEdgesSize()) /
				static_cast<double>(this->Cache.number_of_leaves));
			if (this->GetAbortExecute()) return;
		}

		bbox = this->Cache.octree->bbox(node);
		this->makeVtkOctreeCube(nodeData, bbox, node.depth());

		if (deleteNodeData) delete nodeData;
	}
}

//----------------------------------------------------------------------------
// Create a vtkHexahedron from the octree cell
void vtkVascularOctree::makeVtkOctreeCube(const NodeData* nodeData, const CGAL::Bbox_3& bbox, int depth) {
	Real box_x0, box_y0, box_z0, box_x1, box_y1, box_z1;

	// Hexahedron from octree cell
	box_x0 = bbox.xmin();
	box_y0 = bbox.ymin();
	box_z0 = bbox.zmin();
	box_x1 = bbox.xmax();
	box_y1 = bbox.ymax();
	box_z1 = bbox.zmax();

	Real pointCoordinates[8][3] = {
		{box_x0, box_y0, box_z0},
		{box_x1, box_y0, box_z0},
		{box_x1, box_y1, box_z0},
		{box_x0, box_y1, box_z0},
		{box_x0, box_y0, box_z1},
		{box_x1, box_y0, box_z1},
		{box_x1, box_y1, box_z1},
		{box_x0, box_y1, box_z1}
	};
	vtkNew<vtkHexahedron> hex;
	for (int i = 0; i < 8; ++i)
	{
		all_vtk_points->InsertNextPoint(pointCoordinates[i]);
		hex->GetPointIds()->SetId(i, all_vtk_points->GetNumberOfPoints() - 1);
	}

	// Add the hexahedron to the cell array.
	all_cells->InsertNextCell(hex);
	// Add scalar values to the cell
	healthy_flow_cell_array->InsertNextValue(nodeData->healthy_flow);
	damaged_flow_cell_array->InsertNextValue(nodeData->damaged_flow);
	changed_flow_cell_array->InsertNextValue(nodeData->flow_change());
	segment_count_cell_array->InsertNextValue(static_cast<int>(nodeData->InvolvedEdgesSize()));
	depth_cell_array->InsertNextValue(depth);
	healthy_flow_area_array->InsertNextValue(nodeData->healthy_flow_area);
	damaged_flow_area_array->InsertNextValue(nodeData->damaged_flow_area);

	flow_area_diff_array->InsertNextValue(nodeData->area_diff());
	//flow_area_diff_array->InsertNextValue(nodeData->healthy_flow_area - nodeData->damaged_flow_area);

	radius_change_array->InsertNextValue(nodeData->radius_change);
	average_flow_change_array->InsertNextValue(nodeData->avg_flow_change());

	max_flow_change_array->InsertNextValue(nodeData->max_flow_change());

	average_healthy_flow_array->InsertNextValue(nodeData->average_healthy_flow);
	average_damaged_flow_array->InsertNextValue(nodeData->average_damaged_flow);

	flowin_edges_count_array->InsertNextValue(nodeData->inflow_edges_count);
}


//----------------------------------------------------------------------------
// Create vtkPolyLines from the vascular segments and add them to the vtkPolyData
void vtkVascularOctree::addEdgesToPolyData(vtkPolyData* polyData, int showEdgesUntilLevel, int  maxOctreeLevelsToDisplay) {
	vtkNew<vtkPoints> edges_vtk_points;
	vtkNew<vtkCellArray> edges_vtk_cells;

	vtkNew<VtkRealArray> healthy_radius_array;
	vtkNew<VtkRealArray> damaged_radius_array;
	vtkNew<VtkRealArray> radius_change_array;
	vtkNew<VtkRealArray> flow_change_array;
	vtkNew<VtkRealArray> healthy_flow_array;
	vtkNew<VtkRealArray> damaged_flow_array;
	vtkNew<VtkRealArray> flow_cross_section_change_array;

	healthy_radius_array->SetName(array_name_edges_healthy_radius);
	damaged_radius_array->SetName(array_name_edges_damaged_radius);
	radius_change_array->SetName(array_name_edges_radius_change);
	healthy_flow_array->SetName(array_name_edges_healthy_flow);
	damaged_flow_array->SetName(array_name_edges_damaged_flow);
	flow_change_array->SetName(array_name_edges_flow_change);
	flow_cross_section_change_array->SetName(array_name_edges_flow_cross_section_change);

	if (showEdgesUntilLevel < Cache.octree->depth()) {
		// Only only edges from the specified level or smaller level
#if VTK_VERSION_NUMBER >= 90020210809ULL
		edges_vtk_cells->AllocateEstimate(100, 2);
#endif
		edges_vtk_points->Allocate(200);

		std::unordered_map<size_t, bool> segments_displayed;
		My_Octree_iterator* octree_iterator = nullptr;
		if (maxOctreeLevelsToDisplay > 0) {
			octree_iterator = new Full_Level_iterator(maxOctreeLevelsToDisplay, Cache.octree->root());
		}
		else {
			octree_iterator = new Leaves_iterator(Cache.octree);
		}
		int leaf_counter = 0;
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
						segmentToVtkPolyLine(intersectionData->segmentIndex,
							edges_vtk_points,
							edges_vtk_cells,
							healthy_radius_array,
							damaged_radius_array,
							radius_change_array,
							healthy_flow_array,
							damaged_flow_array,
							flow_change_array,
							flow_cross_section_change_array
						);
					}
				}
			}
		}
		delete octree_iterator;
	}
	else {
		// Show all edges
#if VTK_VERSION_NUMBER >= 90020210809ULL
		edges_vtk_cells->AllocateEstimate(Cache.segments.size(), 2);
#endif
		edges_vtk_points->Allocate(2 * Cache.segments.size());
		for (size_t i = 0, len = Cache.segments.size(); i < len; ++i) {
			segmentToVtkPolyLine(i, edges_vtk_points,
				edges_vtk_cells,
				healthy_radius_array,
				damaged_radius_array,
				radius_change_array,
				healthy_flow_array,
				damaged_flow_array,
				flow_change_array,
				flow_cross_section_change_array);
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
	polyData->GetCellData()->AddArray(flow_cross_section_change_array);
}

//----------------------------------------------------------------------------
// Create a single vtkPolyLine from a CGAL Segment and add scalar values to the vtk arrays
void vtkVascularOctree::segmentToVtkPolyLine(const size_t segment_index,
	vtkNew<vtkPoints>& points,
	vtkNew<vtkCellArray>& cells,
	vtkNew<VtkRealArray>& healthy_radius_array,
	vtkNew<VtkRealArray>& damaged_radius_array,
	vtkNew<VtkRealArray>& radius_change_array,
	vtkNew<VtkRealArray>& healthy_flow_array,
	vtkNew<VtkRealArray>& damaged_flow_array,
	vtkNew<VtkRealArray>& flow_change_array,
	vtkNew<VtkRealArray>& flow_cross_section_change_array) {

	Real r = Cache.radius[segment_index];
	Real r_damaged = Cache.radii_damaged[segment_index];
	Real r_change = (r_damaged + r) > 0 ? 2 * (r_damaged - r) / (r_damaged + r) : 0;
	Real flow = Cache.flow_healthy[segment_index];
	Real flow_damaged = Cache.flow_damaged[segment_index];
	Real flow_change = (flow_damaged + flow) > 0 ? (2 * (flow_damaged - flow) / (flow_damaged + flow)) : 0;


	Real healthy_flow_area = flow * boost::math::constants::pi<Real>() * r * r;
	Real damaged_flow_area = flow_damaged * boost::math::constants::pi<Real>() * r_damaged * r_damaged;
	Real flow_cross_section_change = (damaged_flow_area + healthy_flow_area) > 0 ? (2 * (damaged_flow_area - healthy_flow_area) / (damaged_flow_area + healthy_flow_area)) : 0;

	Segment segment = Cache.segments[segment_index];
	auto& point0 = segment.point(0);
	auto& point1 = segment.point(1);

	points->InsertNextPoint(point0.x(), point0.y(), point0.z());
	points->InsertNextPoint(point1.x(), point1.y(), point1.z());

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
	flow_cross_section_change_array->InsertNextValue(flow_cross_section_change);
}


//----------------------------------------------------------------------------
// Assemble the vtkUnstructuredGrid from the points, hexahedrons and scalar arrays
void vtkVascularOctree::AssembleUnstructuredGrid(vtkInformationVector * outputVector) {
	vtkDebugWithObjectMacro(this, << "Create vtkUnstructuredGrid");
	vtkInformation* outInfo = outputVector->GetInformationObject(0);
	vtkUnstructuredGrid* all_uGrid = vtkUnstructuredGrid::SafeDownCast(outInfo->Get(vtkDataObject::DATA_OBJECT()));
	all_uGrid->SetPoints(this->all_vtk_points);
	all_uGrid->SetCells(VTK_HEXAHEDRON, this->all_cells);
	all_uGrid->GetCellData()->AddArray(this->healthy_flow_cell_array);
	all_uGrid->GetCellData()->AddArray(this->damaged_flow_cell_array);
	all_uGrid->GetCellData()->AddArray(this->changed_flow_cell_array);
	all_uGrid->GetCellData()->AddArray(this->segment_count_cell_array);
	all_uGrid->GetCellData()->AddArray(this->depth_cell_array);
	all_uGrid->GetCellData()->AddArray(this->healthy_flow_area_array);
	all_uGrid->GetCellData()->AddArray(this->damaged_flow_area_array);
	all_uGrid->GetCellData()->AddArray(this->flow_area_diff_array);
	all_uGrid->GetCellData()->AddArray(this->radius_change_array);
	all_uGrid->GetCellData()->AddArray(this->average_flow_change_array);
	all_uGrid->GetCellData()->AddArray(this->max_flow_change_array);
	all_uGrid->GetCellData()->AddArray(this->average_healthy_flow_array);
	all_uGrid->GetCellData()->AddArray(this->average_damaged_flow_array);
	all_uGrid->GetCellData()->AddArray(this->flowin_edges_count_array);
}

//----------------------------------------------------------------------------
// Generate edges of the octree up to a certain level for visualization
void vtkVascularOctree::GenerateEdges(vtkInformationVector * outputVector, const UserParameters & p) {
	if (!p.showEdges) return;
	vtkDebugWithObjectMacro(this, << "Showing edges from " << p.showEdgesUntilLevel
		<< " of " << this->Cache.octree->depth() << " levels");
	vtkInformation* edges_outInfo = outputVector->GetInformationObject(1);
	vtkPolyData* polyData = vtkPolyData::SafeDownCast(edges_outInfo->Get(vtkDataObject::DATA_OBJECT()));
	this->addEdgesToPolyData(polyData, p.showEdgesUntilLevel, p.maxOctreeLevelsToDisplay);
}

//----------------------------------------------------------------------------
// Create the arrays for the filter selection by the user
void vtkVascularOctree::EnsureArraySelectionInitialized() {

	if (this->PointDataArraySelection->GetNumberOfArrays() != 0) return;
	this->PointDataArraySelection->AddArray(this->healthy_flow_cell_array->GetName());
	this->PointDataArraySelection->AddArray(this->damaged_flow_cell_array->GetName());
	this->PointDataArraySelection->AddArray(this->changed_flow_cell_array->GetName());
	this->PointDataArraySelection->AddArray(this->segment_count_cell_array->GetName());
	this->PointDataArraySelection->AddArray(this->depth_cell_array->GetName());
	this->PointDataArraySelection->AddArray(this->healthy_flow_area_array->GetName());
	this->PointDataArraySelection->AddArray(this->damaged_flow_area_array->GetName());
	this->PointDataArraySelection->AddArray(this->flow_area_diff_array->GetName());
	this->PointDataArraySelection->AddArray(this->radius_change_array->GetName());
	this->PointDataArraySelection->AddArray(this->average_flow_change_array->GetName());
	this->PointDataArraySelection->AddArray(this->max_flow_change_array->GetName());
	this->PointDataArraySelection->AddArray(this->average_healthy_flow_array->GetName());
	this->PointDataArraySelection->AddArray(this->average_damaged_flow_array->GetName());
	this->DisableAllScalarSelectionArrays();
}



