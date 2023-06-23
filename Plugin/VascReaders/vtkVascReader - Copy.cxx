// SPDX-License-Identifier: GPL-3.0-or-later
#include <ostream>
#include <sstream>
#include <string>
#include <iostream>
#include <list>
#include <tuple>
#include <unordered_map>
#include <string>
#include <math.h>
#include <iterator>
#include <filesystem>

#include <boost/functional/hash.hpp>
#include <boost/iterator/function_output_iterator.hpp>
#include <boost/optional/optional_io.hpp>
#include <boost/math/constants/constants.hpp>


#include "vtkInformationVector.h"
#include "vtkVascReader.h"
#include "vtkUnstructuredGrid.h"
#include "vtkInformation.h"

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


#include "hdf5.h"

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

// Declare the plugin
vtkStandardNewMacro(vtkVascReader);

namespace PMP = CGAL::Polygon_mesh_processing;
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
typedef std::function<bool(Node)> Split_predicate;

namespace std {
	template<> struct hash<::Vertex> : boost::hash<::Vertex> {};
	template<> struct hash<::Global_coordinates> : boost::hash<::Global_coordinates> {};
	template<> struct hash<::NodeId> : boost::hash<::NodeId> {};
}

using vertex_map = std::unordered_map<Vertex, Point>;

//using node_seg_map = std::unordered_map<Global_coordinates, std::list<Segment*>>;
using node_seg_map = std::unordered_map<NodeId, std::list<Segment*>>;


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


bool operator==(Vertex const& l, Vertex const& r)
{
	return l.x == r.x && l.y == r.y && l.z == r.z;
}

bool operator==(NodeId const& l, NodeId const& r) {
	return l.x == r.x && l.y == r.y && l.z == r.z && l.d == r.d;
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

std::size_t hash_value(NodeId const& n)
{
	using boost::hash_value;
	return hash_value(as_tuple(n));
}

std::ostream& operator<<(std::ostream& os, NodeId ni) {
	return os << "NodeId{(" << ni.x << " " << ni.y << " " << ni.z << ") (" << ni.d << ")}";
}


Point create_point(vertex_map* m, Point_set* points, Vertex const& v) {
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


void add_to_octree_cell(node_seg_map* m, Node const& node, Segment* segment) {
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

std::list<Segment*>* get_from_octree_cell(node_seg_map* m, Node const& node) {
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


float* read_healthy_flow(hid_t file) {
	hid_t dset = H5Dopen2(file, "/FLOW_GROUP/HEALTHY_FLOW_ARRAY", H5P_DEFAULT);

	if (dset < 0) {
		dset = H5Dopen2(file, "/FLOW_GROUP/HEALTHY_CONDUCTANCE_ARRAY", H5P_DEFAULT);
	}

	hsize_t dims[10];
	hid_t space = H5Dget_space(dset);
	int ndims = H5Sget_simple_extent_dims(space, dims, NULL);

	std::cout << "hdf5 matrix dims HEALTHY_FLOW_ARRAY: " << ndims << std::endl;
	std::cout << "   dims: ";
	for (int i = 0; i < ndims; i++) {
		std::cout << dims[i] << " ";
	}
	std::cout << std::endl;

	hsize_t rows = dims[0];

	herr_t status;

	float* arr;
	arr = (float*)malloc(sizeof(float) * rows);

	std::cout << "Read /FLOW_GROUP/HEALTHY_FLOW_ARRAY...." << std::endl;
	status = H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, space, H5P_DEFAULT, arr);

	status = H5Sclose(space);
	status = H5Dclose(dset);
	return arr;
}
float* read_damaged_flow(hid_t file) {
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

	std::cout << "hdf5 matrix dims DAMAGED_FLOW_ARRAY: " << ndims << std::endl;
	std::cout << "   dims: ";
	for (int i = 0; i < ndims; i++) {
		std::cout << dims[i] << " ";
	}
	std::cout << std::endl;

	hsize_t rows = dims[0];

	herr_t status;

	float* arr;
	arr = (float*)malloc(sizeof(float) * rows);

	std::cout << "Read /FLOW_GROUP/DAMAGED_FLOW_ARRAY...." << std::endl;
	status = H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, space, H5P_DEFAULT, arr);

	status = H5Sclose(space);
	status = H5Dclose(dset);
	return arr;
}



int index_of(std::vector<Segment>* vct, Segment* element) {
	auto itr = std::find(vct->begin(), vct->end(), *element);
	if (itr == vct->end())
		return -1;
	return std::distance(vct->begin(), itr);
}



// -----------------------------------------------------------------------------
// Constructor
// Fills the number of input and output objects.
// Initializes the members that need it.
vtkVascReader::vtkVascReader()
{
	FileName = nullptr;
	Cache = nullptr;
	SetNumberOfInputPorts(0);
	SetNumberOfOutputPorts(1);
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
	char* filename = GetFileName();

	vtkWarningWithObjectMacro(this, << "filename: " << filename);


	std::string dataset_filepath = filename;

	int bucket_size = BucketSize > 0 ? BucketSize : 10;



	if (!this->Cache) {
		this->Cache = new VascCache();
	}

	// Create an octree from the points
	UpdateProgress(0.0);
	SetProgressText(("Create octree with bucket size " + std::to_string(bucket_size)).c_str());
	Octree* octree = this->Cache->MakeOctree(filename, bucket_size, this);





	vtkInformation* outInfo = outputVector->GetInformationObject(0);

	vtkUnstructuredGrid* all_uGrid = vtkUnstructuredGrid::SafeDownCast(outInfo->Get(vtkDataObject::DATA_OBJECT()));


	vtkWarningWithObjectMacro(this, << "Length: " << Length);
	vtkWarningWithObjectMacro(this, << "BucketSize: " << BucketSize);
	

	all_uGrid->SetPoints(Cache->all_vtk_points);
	all_uGrid->SetCells(VTK_HEXAHEDRON, Cache->all_cells);
	all_uGrid->GetCellData()->AddArray(Cache->healthy_flow_cell_array);
	all_uGrid->GetCellData()->AddArray(Cache->damaged_flow_cell_array);
	all_uGrid->GetCellData()->AddArray(Cache->changed_flow_cell_array);
	all_uGrid->GetCellData()->AddArray(Cache->segment_count_cell_array);
	all_uGrid->GetCellData()->AddArray(Cache->depth_cell_array);


	return 1;
}

// ----------------------------------------------------------------------------
void vtkVascReader::PrintSelf(std::ostream& os,
	vtkIndent indent)
{
	this->Superclass::PrintSelf(os, indent);
	os << "Filename:        " << FileName << std::endl;
	os << "Length:          " << Length << std::endl;
	os << "LengthInfo:      " << LengthInfo << std::endl;
	os << "MainIterations:  " << MainIterations << std::endl;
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
	SetLengthInfo(0.01);

	return 1;
}




// -----------------------------------------------------------------------------
// Constructor
// Fills the number of input and output objects.
// Initializes the members that need it.
VascCache::VascCache()
{
	FileName = nullptr;
	octree = nullptr;
	this->segments = std::vector<Segment>();
}

VascCache::~VascCache()
{
	delete octree;
}



char* VascCache::GetFileName()
{
	return this->FileName;
}

void VascCache::SetFileName(char* currentFileName)
{
	this->FileName = currentFileName;
	delete this->octree;
	this->octree = nullptr;
}

std::vector<Segment>* VascCache::GetSegments() {
	return &this->segments;
}



Octree* VascCache::MakeOctree(char* file_name, int bucket_size, vtkUnstructuredGridAlgorithm* plugin) {
	if (bucket_size < 1) {
		bucket_size = 1;
	}
	if (!strcmp(file_name, this->FileName)) {
		delete this->octree;
	}


	if (this->octree) {
		if (BucketSize != bucket_size) {
			BucketSize = bucket_size;
			this->octree->refine(CGAL::Orthtrees::Maximum_number_of_inliers(BucketSize));
		}
	} else {
		BucketSize = bucket_size;





		hid_t file = H5Fopen(this->FileName, H5F_ACC_RDONLY, H5P_DEFAULT);

		hid_t dset = H5Dopen2(file, "/GEOM_GROUP/GEOM_ARRAY", H5P_DEFAULT);


		hsize_t dims[10];
		hid_t space = H5Dget_space(dset);
		int ndims = H5Sget_simple_extent_dims(space, dims, NULL);

		std::cout << "hdf5 matrix dims: " << ndims << std::endl;

		for (int i = 0; i < ndims; i++) {
			std::cout << dims[i] << " x ";
		}
		std::cout << std::endl;

		hsize_t rows = dims[0];
		hsize_t cols = dims[1];

		herr_t status;




		std::cout << "Read /GEOM_GROUP/GEOM_ARRAY...." << std::endl;
		//status = H5Dread(dset, H5T_NATIVE_FLOAT, H5S_ALL, space, H5P_DEFAULT, matrix);


		//std::list<Segment> segments;

		segments.clear();

		// Point set will be used to hold our points
		Point_set points;
		points.reserve(rows / 2 > 5000000 ? 5000000 : rows / 2);

		auto m = vertex_map();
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

		float* radius = (float*)malloc(sizeof(float) * rows);

		std::cout << "Create Segments from points.... " << std::endl;

		plugin->SetProgressText("Create Segments from points");
		plugin->UpdateProgress(0.0);

		hsize_t j = 0;
		for (hsize_t row_chunk_index = 0; row_chunk_index < row_chunk_count; ++row_chunk_index) {
			count[0] = row_chunk_index == row_chunk_count - 1 ? rows - (row_chunk_index * row_chunk_size) : row_chunk_size;
			offset[0] = row_chunk_index * row_chunk_size;
			std::cout << "\rReading rows " << offset[0] << " - " << (offset[0] + count[0]) << " " << ((((float)offset[0] / rows) * 100.0)) << "% ..";
			H5Sselect_hyperslab(filespace, H5S_SELECT_SET, offset, NULL, count, NULL);
			H5Sselect_hyperslab(bufferspace, H5S_SELECT_SET, buffer_start, NULL, count, NULL);
			H5Dread(dset, H5T_NATIVE_FLOAT, bufferspace, filespace, H5P_DEFAULT, buffer);
			std::cout << ".";
			for (hsize_t i = 0; i < count[0]; i++) {
				x0 = buffer[cols * i];
				y0 = buffer[cols * i + 1];
				z0 = buffer[cols * i + 2];
				x1 = buffer[cols * i + 3];
				y1 = buffer[cols * i + 4];
				z1 = buffer[cols * i + 5];
				radius[j++] = buffer[cols * i + 6];

				v = { x0, y0, z0 };
				p0 = create_point(&m, &points, v);
				v = { x1, y1, z1 };
				p1 = create_point(&m, &points, v);
				segments.push_back(Segment(p0, p1));
			}
			std::cout << ".                          ";

			if (m.size() > 500000) {
				//std::cout << "Clearing points map" << std::endl;
				m.clear();
				m.reserve(500000);
			}



			// update progress bar
			plugin->UpdateProgress(static_cast<double>(offset[0]) / static_cast<double>(rows));
			if (plugin->GetAbortExecute())
			{
				return 0;
			}


		}
		std::cout << std::endl;


		std::cout << "Reading geometry finished!" << std::endl;

		std::cout << std::endl << "Found " << points.number_of_points() << " points" << std::endl;

		std::cout << "Found " << segments.size() << " segments\n" << std::endl;

		m.clear();

		free(buffer);
		H5Dclose(dset);
		H5Sclose(space);
		H5Sclose(bufferspace);
		H5Sclose(filespace);




		this->octree = new Octree(points, points.point_map());
		this->octree->refine(CGAL::Orthtrees::Maximum_number_of_inliers(BucketSize));






		// Add edges into octree
		plugin->SetProgressText("Sort edges into octree");
		plugin->UpdateProgress(0.0);
		std::cout << "Sort edges into octree" << std::endl;
		auto octree_segments = node_seg_map();

		float seg_bbox_xmin, seg_bbox_xmax, seg_bbox_ymin, seg_bbox_ymax, seg_bbox_zmin, seg_bbox_zmax;
		Bbox seg_bbox, node_bbox;

		int i = 0;
		for (auto iter = segments.begin(); iter != segments.end(); ++iter) {
			seg_bbox = iter->bbox();
			seg_bbox_xmin = seg_bbox.xmin();
			seg_bbox_xmax = seg_bbox.xmax();
			seg_bbox_ymin = seg_bbox.ymin();
			seg_bbox_ymax = seg_bbox.ymax();
			seg_bbox_zmin = seg_bbox.zmin();
			seg_bbox_zmax = seg_bbox.zmax();

			Node node = octree->locate(iter->point(0)); // start with leaf
			node_bbox = octree->bbox(node);

			// Check if the segment is inside the bbox
			while (seg_bbox_xmin < node_bbox.xmin() || seg_bbox_xmax > node_bbox.xmax() ||
				seg_bbox_ymin < node_bbox.ymin() || seg_bbox_ymax > node_bbox.ymax() ||
				seg_bbox_zmin < node_bbox.zmin() || seg_bbox_zmax > node_bbox.zmax()) {
				// it's not -> go one level up
				node = node.parent();
				node_bbox = octree->bbox(node);
			}
			add_to_octree_cell(&octree_segments, node, &(*iter));


			if (!(++i % 100000)) {
				plugin->UpdateProgress(static_cast<double>(i) / static_cast<double>(segments.size()));
				if (plugin->GetAbortExecute())
				{
					return 0;
				}
			}

		}
		std::cout << std::endl;



		healthy_flow_cell_array->Reset();
		damaged_flow_cell_array->Reset();
		changed_flow_cell_array->Reset();
		segment_count_cell_array->Reset();
		depth_cell_array->Reset();


		all_cells->Reset();
		all_vtk_points->Reset();


		healthy_flow_cell_array->SetName("Healthy Flow");
		damaged_flow_cell_array->SetName("Damaged Flow");
		changed_flow_cell_array->SetName("Flow Change");
		segment_count_cell_array->SetName("Segment Count");
		depth_cell_array->SetName("Octree depth");



		int max = 0;

		/*
		for (auto iter = octree_segments.begin(); iter != octree_segments.end(); ++iter) {
			max = max > iter->second.size() ? max : iter->second.size();
			//if (iter->second.size() > 1000) {
			//	std::cout << "Node: " << (iter->first)[0] << "," << (iter->first)[1] << "," << (iter->first)[2] << std::endl;
			//}
		}
		std::cout << "Max number of segments per cell: " << max << std::endl;
		std::cout << "Number of segments in root:      " << octree_segments[nodeId(octree.root())].size() << std::endl;
		*/

		plugin->UpdateProgress(0.0);

		uint64_t intersection_count = 0;
		plugin->SetProgressText("Read flow values");
		std::cout << std::endl << "Read flow values from hdf5:" << std::endl;
		float* healthy_flows = read_healthy_flow(file);
		std::cout << std::endl << std::endl;

		std::cout << std::endl << "Read damaged flow values from hdf5:" << std::endl;
		plugin->SetProgressText("Read damaged flow values");
		float* damaged_flows = read_damaged_flow(file);

		if (damaged_flows == nullptr) {
			std::cout << "!!! This file has no damaged flow, using healthy flow." << std::endl;
			damaged_flows = healthy_flows;
		}

		std::cout << std::endl << std::endl;

		plugin->SetProgressText("Create hash map for flow values");
		std::cout << std::endl << "Create hash map for flow values" << std::endl;
		std::unordered_map<Segment*, size_t> segment_index_map;
		size_t index = 0;
		for (auto iter = segments.begin(); iter != segments.end(); ++iter) {
			segment_index_map[&(*iter)] = index++;
		}
		std::cout << std::endl << std::endl;




		// Traverse octree using Leaves_traversal
		std::list<std::list<Segment*>*> interesting_segments = std::list<std::list<Segment*>*>();

		std::list<std::list<Segment*>*> contained_segments = std::list<std::list<Segment*>*>();
		std::cout << std::endl << "Traverse octree leaves and calculate intersections..." << std::endl;
		plugin->SetProgressText("Traverse octree leaves and calculate intersections...");

		int leaves_counter = 0;
		for (Octree::Node leaf : octree->traverse<CGAL::Orthtrees::Leaves_traversal>()) {
			++leaves_counter;
		}
		std::cout << "Leaves: " << leaves_counter << std::endl;

		plugin->SetProgressText(("Traverse octree leaves and calculate intersections... " + std::to_string(leaves_counter)).c_str());
		plugin->UpdateProgress(0.0);

		int leaf_counter = 0;
		for (Octree::Node leaf : octree->traverse<CGAL::Orthtrees::Leaves_traversal>()) {
			leaf_counter++;

			if (!(leaf_counter % 100)) {
				plugin->UpdateProgress(static_cast<double>(leaf_counter) / static_cast<double>(leaves_counter));
				if (plugin->GetAbortExecute())
				{
					return 0;
				}
			}


			auto bbox = octree->bbox(leaf);

			// Calculate intersection of the segment with the cell


			float sum = 0.0;
			int segment_counter = 0;
			float total_healthy_flow = 0.0;
			float total_damaged_flow = 0.0;


			float r, segment_volume;

			// Segments that are fully contained in the cell
			auto contained_segments = get_from_octree_cell(&octree_segments, leaf);
			if (contained_segments) {
				for (auto segment = contained_segments->begin(); segment != contained_segments->end(); ++segment) {
					auto segment_index = segment_index_map[*segment];
					r = radius[segment_index];
					segment_volume = boost::math::constants::pi<float>() * r * r * length(*segment);
					total_healthy_flow += segment_volume * healthy_flows[segment_index];
					total_damaged_flow += segment_volume * damaged_flows[segment_index];
					segment_counter++;
				}
			}

			// Get all the segments potentially intersecting or inside the cell
			interesting_segments.clear();
			Node parent = leaf.parent();
			while (!parent.is_null()) {
				auto new_segment_list = get_from_octree_cell(&octree_segments, parent);
				if (new_segment_list) {
					interesting_segments.push_back(new_segment_list);
				}
				parent = parent.parent();
			}

			// Check if segments from higher levels intersect with this cell
			for (auto interesting_segments_iter = interesting_segments.begin(); interesting_segments_iter != interesting_segments.end(); ++interesting_segments_iter) {
				for (auto segment = (*interesting_segments_iter)->begin(); segment != (*interesting_segments_iter)->end(); ++segment) {
					// Calculate intersection of the segment with the cell

					// TODO calculate neighboring cells if they share the parent, because we already have a list of the interesting segments at this point
					// TODO then skip them in the next iteration

					// TODO parallelize the loop over the leaves?

					// TODO subclass Segment class and store radius, flow, damage in there

					auto intersection = CGAL::intersection(**segment, bbox);
					if (intersection) {
						if (const Segment* partial_segment = boost::get<Segment>(&*intersection)) {
							segment_counter++;

							float segment_length = length(*segment);
							float contained_length = length(partial_segment);

							auto segment_index = segment_index_map[*segment];

							// TODO Sum_segments[segment_volume  * segment_flow] / (cell_volume) = volume/time
							// TODO Sum_segments[PI*radius^2*partial_length  * flow] / (cell_volume)

							r = radius[segment_index];
							float contained_segment_volume = boost::math::constants::pi<float>() * r * r * contained_length;


							sum = partial_segment->squared_length();

							intersection_count++;

							total_healthy_flow += healthy_flows[segment_index] * contained_segment_volume;
							total_damaged_flow += damaged_flows[segment_index] * contained_segment_volume;

						}
						else {
							/*
							std::cout << "Intersection Point:" << std::endl;
							const Point* p = boost::get<Point>(&*intersection);
							std::cout << *p << std::endl;
							std::cout << leaf << std::endl;
							*/
						}

					}
				}
			}

			if (segment_counter == 0) {
				// skip empty cells
				continue;
			}


			float cell_volume = volume(bbox);
			float cell_healthy_flow = segment_counter > 0 ? total_healthy_flow / cell_volume : 0;
			float cell_damaged_flow = segment_counter > 0 ? total_damaged_flow / cell_volume : 0;
			float cell_changed_flow = segment_counter > 0 ? 2 * (cell_damaged_flow - cell_healthy_flow) / (cell_damaged_flow + cell_healthy_flow) : 0;



			// Hexahedron

			float box_x0, box_y0, box_z0, box_x1, box_y1, box_z1;

			box_x0 = bbox.xmin();
			box_y0 = bbox.ymin();
			box_z0 = bbox.zmin();
			box_x1 = bbox.xmax();
			box_y1 = bbox.ymax();
			box_z1 = bbox.zmax();

			std::vector<std::array<float, 3>> pointCoordinates;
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

			for (auto i = 0; i < pointCoordinates.size(); ++i)
			{
				all_vtk_points->InsertNextPoint(pointCoordinates[i].data());
				hex->GetPointIds()->SetId(i, all_vtk_points->GetNumberOfPoints() - 1);
			}

			// Add the hexahedron to a cell array.
			all_cells->InsertNextCell(hex);
			healthy_flow_cell_array->InsertNextValue(cell_healthy_flow);
			damaged_flow_cell_array->InsertNextValue(cell_damaged_flow);
			changed_flow_cell_array->InsertNextValue(cell_changed_flow);
			segment_count_cell_array->InsertNextValue(segment_counter);
			depth_cell_array->InsertNextValue(leaf.depth());

		}

		std::cout << "Total intersections: " << intersection_count << std::endl;

		status = H5Fclose(file);


	}







	return this->octree;
}

