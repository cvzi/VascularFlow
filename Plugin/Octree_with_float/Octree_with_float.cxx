#include <string>
#include <iostream>
#include <list>
#include <tuple>
#include <unordered_map>
#include <math.h>
#include <iterator>
//#include <filesystem>
#include <stack>

#include <vtk_hdf5.h>

#include <boost/functional/hash.hpp>
#include <boost/iterator/function_output_iterator.hpp>
#include <boost/optional/optional_io.hpp>
#include <boost/math/constants/constants.hpp>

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


#include <vtkAutoInit.h>

VTK_MODULE_INIT(vtkRenderingOpenGL2);
VTK_MODULE_INIT(vtkRenderingFreeType);
VTK_MODULE_INIT(vtkInteractionStyle);

#include <vtkSmartPointer.h>
#include <vtkTextActor.h>
#include <vtkRenderer.h>
#include <vtkRenderWindow.h>
#include <vtkRenderWindowInteractor.h>
#include <vtkRendererCollection.h>
#include <vtkActor.h>
#include <vtkCamera.h>
#include <vtkCellArray.h>
#include <vtkDataSetMapper.h>
#include <vtkGlyph3D.h>
#include <vtkHexahedron.h>
#include <vtkLineSource.h>
#include <vtkPolyLine.h>
#include <vtkPolyData.h>
#include <vtkPolyDataMapper.h>
#include <vtkNamedColors.h>
#include <vtkNew.h>
#include <vtkFloatArray.h>
#include <vtkCellData.h>
#include <vtkPoints.h>
#include <vtkProperty.h>
#include <vtkRenderWindow.h>
#include <vtkRenderWindowInteractor.h>
#include <vtkRenderer.h>
#include <vtkSphereSource.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLPolyDataWriter.h>
#include <vtkXMLUnstructuredGridWriter.h>
#include <vtkInteractorStyleTrackballCamera.h>

#include "Octree_with_float.h"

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


namespace {

	// Define interaction style
	class KeyPressInteractorStyle : public vtkInteractorStyleTrackballCamera
	{
	public:

		vtkSmartPointer<vtkPolyData> polyData;
		vtkSmartPointer<vtkUnstructuredGrid> uGrid;
		Octree* octree;
		node_seg_map* octree_segments;
		Node last_node;
		vtkSmartPointer<vtkActor> graph_actor;
		bool only_flowin;

		static KeyPressInteractorStyle* New();
		vtkTypeMacro(KeyPressInteractorStyle, vtkInteractorStyleTrackballCamera);



		KeyPressInteractorStyle() {
			octree = nullptr;
			octree_segments = nullptr;
		}


		virtual void OnKeyPress() override
		{
			// Get the keypress
			vtkRenderWindowInteractor* rwi = this->Interactor;
			std::string key = rwi->GetKeySym();

			// Output the key that was pressed
			std::cout << "Pressed " << key << std::endl;

			// Handle an arrow key
			bool should_update = false;
			bool child = false;
			bool parent = false;
			Point point = Point();
			bool goto_point = false;
			bool change_direction = false;
			Local_coordinates direction = Local_coordinates();
			// Direction:   LEFT  RIGHT  DOWN    UP  BACK FRONT
			// direction:    000    001   010   011   100   101
			auto bbox = octree->bbox(last_node);
			auto center = octree->barycenter(last_node);
			float x = center.x();
			float y = center.y();
			float z = center.z();
			if (key == "x")
			{
				x -= bbox.x_span() / 1.9;
				change_direction = true;
				should_update = true;
			}
			else if (key == "X")
			{
				x += bbox.x_span() / 1.9;
				change_direction = true;
				should_update = true;
			}
			else if (key == "y")
			{
				y -= bbox.y_span() / 1.9;
				change_direction = true;
				should_update = true;
			}
			else if (key == "Y")
			{
				y += bbox.y_span() / 1.9;
				change_direction = true;
				should_update = true;
			}
			else if (key == "z")
			{
				z -= bbox.z_span() / 1.9;
				change_direction = true;
				should_update = true;
			}
			else if (key == "Z")
			{
				z += bbox.z_span() / 1.9;
				change_direction = true;
				should_update = true;
			}
			/*
			if (key == "x")
			{
				direction[0] = false;
				change_direction = true;
				should_update = true;
			}
			else if (key == "X")
			{
				direction[0] = true;
				change_direction = true;
				should_update = true;
			}
			else if (key == "y")
			{
				direction[1] = false;
				change_direction = true;
				should_update = true;
			}
			else if (key == "Y")
			{
				direction[0] = true;
				direction[1] = true;
				change_direction = true;
				should_update = true;
			}
			else if (key == "z")
			{
				direction[2] = true;
				change_direction = true;
				should_update = true;
			}
			else if (key == "Z")
			{
				direction[0] = true;
				direction[2] = true;
				change_direction = true;
				should_update = true;
			}
			*/
			else if (key == "c")
			{
				child = true;
				should_update = true;
			}
			else if (key == "p")
			{
				parent = true;
				should_update = true;
			}
			else if (key == "g")
			{
				graph_actor->SetVisibility(!graph_actor->GetVisibility());
				should_update = true;
			}
			else if (key == "o")
			{
				point = Point(0.0, 0.0, 0.0);
				goto_point = true;
				should_update = true;
			}
			else if (key == "i")
			{
				only_flowin = !only_flowin;
				should_update = true;
			}

			// Handle a "normal" key
			if (key == "a")
			{
				std::cout << "The a key was pressed." << std::endl;
			}


			if (should_update) {
				Node next_node = last_node;
				if (child) {
					if (!last_node.is_leaf()) {
						next_node = last_node[0];
					}
					else {
						std::cout << "Node is a leaf node." << std::endl;
					}
				}
				if (parent) {
					if (!last_node.is_root()) {
						next_node = last_node.parent();
					}
					else {
						std::cout << "Node is root node." << std::endl;
					}
				}

				if (goto_point) {
					next_node = octree->locate(point);
				}


				if (change_direction) {
					//next_node = last_node.adjacent_node(direction);
					next_node = octree->locate(Point(x, y, z));
				}

				if (next_node.is_null()) {
					std::cout << "next_node is null" << std::endl;
					next_node = last_node;
				}
				else {
					std::cout << "next node: " << next_node << std::endl;
					std::cout << "           " << octree->barycenter(next_node) << std::endl;
					last_node = makeIntersectionsVtk(next_node, only_flowin, octree, octree_segments, polyData, uGrid);

				}

				rwi->GetRenderWindow()->GetRenderers()->GetFirstRenderer()->Render();

				rwi->GetRenderWindow()->Render();
			}



			// Forward events
			vtkInteractorStyleTrackballCamera::OnKeyPress();
		}
	};
	vtkStandardNewMacro(KeyPressInteractorStyle);

} // namespace


void recursivlyAddChildSegments(Node const& node, node_seg_map* octree_segments, std::list<std::list<Segment*>*>* contained_segments) {
	if (node.is_null()) {
		return;
	}

	auto new_segments = get_from_octree_cell(octree_segments, node);
	if (new_segments) {
		contained_segments->push_back(new_segments);
	}
	if (node.is_leaf()) {
		return;
	}
	for (int i = 0; i < 8; ++i) {
		Node child = node[i];
		if (child.is_null()) {
			continue;
		}
		recursivlyAddChildSegments(child, octree_segments, contained_segments);
	}
}

Node makeIntersectionsVtk(Node node, bool only_flowin, Octree* octree, node_seg_map* octree_segments, vtkSmartPointer<vtkPolyData> polyData, vtkSmartPointer<vtkUnstructuredGrid> uGrid) {
	std::cout << "makeIntersectionsVtk for " << node << "" << std::endl;

	vtkNew<vtkPoints> linePoints;
	vtkNew<vtkCellArray> lineCells;

	auto bbox = octree->bbox(node);

	// Get all the segments potentially intersecting or inside the cell
	std::list<std::list<Segment*>*> interesting_segments = std::list<std::list<Segment*>*>();

	// Get all the segments potentially intersecting or inside the cell
	Node parent = node.parent();
	while (!parent.is_null()) {

		auto new_segments = get_from_octree_cell(octree_segments, parent);
		if (new_segments) {
			interesting_segments.push_back(new_segments);
		}
		parent = parent.parent();
	}

	// Add all the segments completely contained in the cell
	// TODO segments from this node and all the children don't need to be interseced with the cell because they are already fully inside the cell
	recursivlyAddChildSegments(node, octree_segments, &interesting_segments);

	// Calculate intersection of the segment with the cell
	float sum = 0.0;
	int count_intersections = 0;
	for (auto interesting_segments_iter = interesting_segments.begin(); interesting_segments_iter != interesting_segments.end(); ++interesting_segments_iter) {
		for (auto segment = (*interesting_segments_iter)->begin(); segment != (*interesting_segments_iter)->end(); ++segment) {
			// Calculate intersection of the segment with the cell

			//Iso_cuboid cell = Iso_cuboid(Point(-12.0, -2.0, 1.0), Point(-10.0, 1.0, -1.0));

			auto intersection = CGAL::intersection(**segment, bbox);

			if (intersection) {
				if (const Segment* partial_segment = boost::get<Segment>(&*intersection)) {
					count_intersections++;
					//std::cout << "Intersection Segment: " << *partial_segment << std::endl;
					Point p_start = partial_segment->point(0);
					Point p_end = partial_segment->point(1);

					float p0[3] = { p_start.x(),  p_start.y(),  p_start.z() };
					float p1[3] = { p_end.x(),   p_end.y(),   p_end.z() };


					if (only_flowin) {
						CGAL::Point_3 segment_point_0 = (*segment)->min();
						CGAL::Point_3 contained_segment_point_0 = partial_segment->min();

						auto p0 = (*segment)->point(0);
						auto p1 = (*segment)->point(1);
						if (p0.x() <= bbox.xmin() || p0.x() >= bbox.xmax() || p0.y() <= bbox.ymin() || p0.y() >= bbox.ymax() || p0.z() <= bbox.zmin() || p0.z() >= bbox.zmax()
							|| p1.x() <= bbox.xmin() || p1.x() >= bbox.xmax() || p1.y() <= bbox.ymin() || p1.y() >= bbox.ymax() || p1.z() <= bbox.zmin() || p1.z() >= bbox.zmax()
							) {
							// Edge is NOT completely inside of the cell
						}
						else {
							// Edge is completely inside of the cell
							continue;
						}
					}

					linePoints->InsertNextPoint(p0);
					linePoints->InsertNextPoint(p1);


					vtkNew<vtkPolyLine> polyLine;
					polyLine->GetPointIds()->SetNumberOfIds(2);
					polyLine->GetPointIds()->SetId(0, linePoints->GetNumberOfPoints() - 2);
					polyLine->GetPointIds()->SetId(1, linePoints->GetNumberOfPoints() - 1);
					lineCells->InsertNextCell(polyLine);
				}
				else {
					std::cout << "Intersection Point:" << std::endl;
					const Point* p = boost::get<Point>(&*intersection);
					std::cout << *p << std::endl;
					std::cout << node << std::endl;

					// Use the whole segment for now
					Point p_start = (*segment)->point(0);
					Point p_end = (*segment)->point(1);

					float p0[3] = { p_start.x(),  p_start.y(),  p_start.z() };
					float p1[3] = { p_end.x(),   p_end.y(),   p_end.z() };

					linePoints->InsertNextPoint(p0);
					linePoints->InsertNextPoint(p1);


					vtkNew<vtkPolyLine> polyLine;
					polyLine->GetPointIds()->SetNumberOfIds(2);
					polyLine->GetPointIds()->SetId(0, linePoints->GetNumberOfPoints() - 2);
					polyLine->GetPointIds()->SetId(1, linePoints->GetNumberOfPoints() - 1);
					lineCells->InsertNextCell(polyLine);


				}

			}
		}
	}
	std::cout << "   #intersections: " << count_intersections << "" << std::endl;

	// Add the points to the dataset
	polyData->SetPoints(linePoints);

	// Add the lines to the dataset
	polyData->SetLines(lineCells);



	// Hexahedron
	vtkNew<vtkPoints> vtk_points;
	vtkNew<vtkCellArray> cells;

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
		vtk_points->InsertNextPoint(pointCoordinates[i].data());
		hex->GetPointIds()->SetId(i, i);
	}

	// Add the hexahedron to a cell array.
	vtkNew<vtkCellArray> hexs;
	hexs->InsertNextCell(hex);

	// Add the points and hexahedron to an unstructured grid.
	uGrid->Reset();
	uGrid->SetPoints(vtk_points);
	uGrid->SetCells(hex->GetCellType(), hexs);

	uGrid->Modified();
	polyData->Modified();

	return node;
}

void makeGraphVtk(vtkSmartPointer<vtkPolyData> graph_polyData, std::vector<Segment>* segments) {
	vtkNew<vtkPoints> graph_points;
	vtkNew<vtkCellArray> graph_polylines;
	for (auto iter = segments->begin(); iter != segments->end(); ++iter) {
		auto p0 = iter->point(0);
		auto p1 = iter->point(1);
		graph_points->InsertNextPoint(p0.x(), p0.y(), p0.z());
		graph_points->InsertNextPoint(p1.x(), p1.y(), p1.z());

		vtkNew<vtkPolyLine> polyLine;
		polyLine->GetPointIds()->SetNumberOfIds(2);
		polyLine->GetPointIds()->SetId(0, graph_points->GetNumberOfPoints() - 2);
		polyLine->GetPointIds()->SetId(1, graph_points->GetNumberOfPoints() - 1);

		graph_polylines->InsertNextCell(polyLine);
	}
	graph_polyData->SetPoints(graph_points);
	graph_polyData->SetLines(graph_polylines);
}




int main(int ac, char* av[])
{

	if (ac < 2) {
		std::cerr << "Usage: " << av[0] << " <dataset_filepath>\n";
		return 1;
	}

	//std::string dataset_filepath = "D:\\vasc\\30gen_3d_network.h5"; //	2,147,483,646 edges
	//std::string dataset_filepath = "C:\\vasc\\27gen_3d_network.h5"; //	  268,435,454 edges
	//std::string dataset_filepath = "D:\\vasc\\27gen_3d_network.h5"; //	  268,435,454 edges
	//std::string dataset_filepath = "C:\\vasc\\25gen_3d_network.h5"; //	   67,108,862 edges
	//std::string dataset_filepath = "D:\\vasc\\25gen_3d_network.h5"; //	   67,108,862 edges
	//std::string dataset_filepath = "C:\\vasc\\rad\\19gen_5e5P.h5"; //		    1,048,574 edges
	//std::string dataset_filepath = "C:\\vasc\\rad\\15gen_1mil.h5"; //		     65,534 edges
	//std::string dataset_filepath = "C:\\vasc\\rad\\10gen-1mil.h5";
	//std::string dataset_filepath = "C:\\vasc\\rad\\5gen-1mil.h5";
	//std::string dataset_filepath = "/export/home/c/Desktop/vasc/rad_10gen-1mil.h5";
	std::string dataset_filepath = av[1];
	std::cout << "Dataset path: " << dataset_filepath << '\n';


	int bucket_size = 2;


	if (ac > 2) {
		dataset_filepath = av[1];
		bucket_size = atoi(av[2]);
	} else if (ac > 1) {
		dataset_filepath = av[1];
		std::cout << "Using default bucket size: "<< bucket_size << std::endl;
	} else {
		std::cout << "Using default file: "<< dataset_filepath << std::endl << std::endl;
		std::cout << "Usage: Octree_with_float <path_to_hdf5_file> [bucket_size]" << std::endl << std::endl;
	}


	hid_t file = H5Fopen(dataset_filepath.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);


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
	std::vector<Segment> segments;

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

	// Create an octree from the points
	std::cout << "Create octree..." << std::endl;
	Octree octree(points, points.point_map());

	std::cout << "Octree created!" << std::endl;
	std::cout << "Octree depth:" << octree.depth() << std::endl << std::endl;
	std::cout << "Refine octree to bucket size " << bucket_size << " ..." << std::endl;
	// Build the octree with a small bucket size, using a more verbose method
	octree.refine(CGAL::Orthtrees::Maximum_number_of_inliers(bucket_size));
	std::cout << "Octree refined!" << std::endl;
	std::cout << "Octree depth:" << octree.depth() << std::endl << std::endl;


	// TODO remove empty octree cells



	vtkNew<vtkUnstructuredGrid> all_uGrid;
	vtkNew<vtkCellArray> all_cells;
	vtkNew<vtkPoints> all_vtk_points;
	vtkNew<vtkFloatArray> healthy_flow_cell_array;
	vtkNew<vtkFloatArray> damaged_flow_cell_array;
	vtkNew<vtkFloatArray> changed_flow_cell_array;
	vtkNew<vtkIntArray> segment_count_cell_array;

	healthy_flow_cell_array->SetName("Healthy Flow");
	damaged_flow_cell_array->SetName("Damaged Flow");
	changed_flow_cell_array->SetName("Flow Change");
	segment_count_cell_array->SetName("Segment Count");

	// Add edges into octree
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

		Node node = octree.locate(iter->point(0)); // start with leaf
		node_bbox = octree.bbox(node);

		// Check if the segment is inside the bbox
		while (seg_bbox_xmin < node_bbox.xmin() || seg_bbox_xmax > node_bbox.xmax() ||
			seg_bbox_ymin < node_bbox.ymin() || seg_bbox_ymax > node_bbox.ymax() ||
			seg_bbox_zmin < node_bbox.zmin() || seg_bbox_zmax > node_bbox.zmax()) {
			// it's not -> go one level up
			node = node.parent();
			node_bbox = octree.bbox(node);
		}
		add_to_octree_cell(&octree_segments, node, &(*iter));

		if (++i % 500000 == 0) {
			std::cout << "\r" << ((((float)i / segments.size()) * 100.0)) << "%      ";
		}

	}
	std::cout << std::endl;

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



	uint64_t intersection_count = 0;


	std::cout << std::endl << "Read flow values from hdf5:" << std::endl;
	float* healthy_flows = read_healthy_flow(file);
	std::cout << std::endl << std::endl;

	std::cout << std::endl << "Read damaged flow values from hdf5:" << std::endl;
	float* damaged_flows = read_damaged_flow(file);

	if (damaged_flows == nullptr) {
		std::cout << "!!! This file has no damaged flow, using healthy flow." << std::endl;
		damaged_flows = healthy_flows;
	}

	std::cout << std::endl << std::endl;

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
	int leaves_counter = 0;
	for (Octree::Node leaf : octree.traverse<CGAL::Orthtrees::Leaves_traversal>()) {
		++leaves_counter;
	}
	std::cout << "Leaves: " << leaves_counter << std::endl;

	int leaf_counter = 0;
	for (Octree::Node leaf : octree.traverse<CGAL::Orthtrees::Leaves_traversal>()) {
		leaf_counter++;
		if (leaf_counter % 100 == 0)
			std::cout << "\r" << ((float)leaf_counter / leaves_counter * 100.0) << "%                   ";


		auto bbox = octree.bbox(leaf);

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

					} else {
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

	}

	std::cout << "Total intersections: " << intersection_count << std::endl;

	status = H5Fclose(file);

	/*


	all_uGrid->SetPoints(all_vtk_points);
	all_uGrid->SetCells(VTK_HEXAHEDRON, all_cells);
	all_uGrid->GetCellData()->AddArray(healthy_flow_cell_array);
	all_uGrid->GetCellData()->AddArray(damaged_flow_cell_array);
	all_uGrid->GetCellData()->AddArray(changed_flow_cell_array);
	all_uGrid->GetCellData()->AddArray(segment_count_cell_array);


	vtkNew<vtkXMLUnstructuredGridWriter> writer3;


	std::stringstream filename;
	auto filetitle = boost::filesystem::path(dataset_filepath).stem();
	filename << "C:\\Users\\cuzi\\Desktop\\" << filetitle.string() << ".vtu";
	auto vtu_file = filename.str().c_str();
	std::cout << "Writing unstructured grid to " << vtu_file << std::endl;
	writer3->SetFileName(vtu_file);
	writer3->SetInputData(all_uGrid);
	writer3->Write();
	all_uGrid->Delete();
	all_cells->Delete();
	all_vtk_points->Delete();
	healthy_flow_cell_array->Delete();
	damaged_flow_cell_array->Delete();


	*/



	std::cout << "############# VTK ############" << std::endl;



	vtkNew<vtkNamedColors> colors;




	// Create a polydata to store everything in
	vtkSmartPointer<vtkPolyData> intersections_polyData = vtkSmartPointer<vtkPolyData>::New();
	vtkSmartPointer<vtkUnstructuredGrid> intersections_uGrid = vtkSmartPointer<vtkUnstructuredGrid>::New();

	Point my_point(-0.1, -0.3, -0.08);
	Node start_node = octree.locate(my_point);

	start_node = makeIntersectionsVtk(start_node, false, &octree, &octree_segments, intersections_polyData, intersections_uGrid);
	std::cout << "Done!" << std::endl;


	// Create the geometry of the graph
	vtkSmartPointer<vtkPolyData> graph_polyData = vtkSmartPointer<vtkPolyData>::New();
	std::cout << "makeGraphVtk()" << std::endl;
	if (segments.size() < 2000000) {
		makeGraphVtk(graph_polyData, &segments);
		std::cout << "Done!" << std::endl;
	}
	else {
		std::cout << "Skipping!" << std::endl;
	}



	vtkNew<vtkSphereSource> sphere;
	sphere->SetCenter(0, 0, 0);
	sphere->SetRadius(0.01);
	sphere->SetThetaResolution(10);
	sphere->SetPhiResolution(10);

	vtkNew<vtkGlyph3D> glyph;
	glyph->SetInputData(intersections_polyData);
	glyph->SetOrient(1);
	glyph->SetColorMode(1);
	// glyph->ScalingOn();
	glyph->SetScaleMode(2);
	glyph->SetScaleFactor(0.25);
	glyph->SetSourceConnection(sphere->GetOutputPort());



	// Set the background color.
	std::array<unsigned char, 4> bkg{{51, 77, 102, 255}};
	colors->SetColor("BkgColor", bkg.data());


	// Visualize
	vtkNew<vtkDataSetMapper> mapper;
	mapper->SetInputData(intersections_uGrid);

	vtkNew<vtkActor> actor;
	actor->GetProperty()->SetColor(colors->GetColor3d("PeachPuff").GetData());
	actor->GetProperty()->SetOpacity(0.3);
	actor->SetMapper(mapper);



	vtkNew<vtkPolyDataMapper> intersectionPointMapper;
	intersectionPointMapper->SetInputConnection(glyph->GetOutputPort());

	vtkNew<vtkPolyDataMapper> intersectionSegmentMapper;
	intersectionSegmentMapper->SetInputData(intersections_polyData);


	vtkNew<vtkActor> intersectionPointActor;
	intersectionPointActor->SetMapper(intersectionPointMapper);
	intersectionPointActor->GetProperty()->SetLineWidth(4);
	intersectionPointActor->GetProperty()->SetColor(colors->GetColor3d("Crimson").GetData());
	intersectionPointActor->GetProperty()->SetOpacity(1.0);

	vtkNew<vtkActor> intersectionSegmentActor;
	intersectionSegmentActor->SetMapper(intersectionSegmentMapper);
	intersectionSegmentActor->GetProperty()->SetColor(colors->GetColor3d("Crimson").GetData());
	intersectionSegmentActor->GetProperty()->SetOpacity(1.0);



	vtkNew<vtkPolyDataMapper> graphMapper;
	graphMapper->SetInputData(graph_polyData);


	vtkSmartPointer<vtkActor> graphActor = vtkSmartPointer<vtkActor>::New();
	graphActor->SetVisibility(false);
	graphActor->SetMapper(graphMapper);
	graphActor->GetProperty()->SetLineWidth(1);
	graphActor->GetProperty()->SetColor(colors->GetColor3d("White").GetData());
	graphActor->GetProperty()->SetOpacity(0.3);

	vtkNew<vtkRenderer> renderer;
	vtkNew<vtkRenderWindow> renderWindow;
	renderWindow->AddRenderer(renderer);
	renderWindow->SetWindowName("Lines");

	// An interactor
	vtkNew<vtkRenderWindowInteractor> renderWindowInteractor;
	renderWindowInteractor->SetRenderWindow(renderWindow);

	vtkNew<KeyPressInteractorStyle> style;
	style->polyData = intersections_polyData;
	style->uGrid = intersections_uGrid;
	style->octree = &octree;
	style->octree_segments = &octree_segments;
	style->last_node = start_node;
	style->graph_actor = graphActor;

	renderWindowInteractor->SetInteractorStyle(style);
	style->SetCurrentRenderer(renderer);


	renderer->SetBackground(colors->GetColor3d("Silver").GetData());
	renderer->AddActor(actor);
	renderer->AddActor(intersectionSegmentActor);
	renderer->AddActor(intersectionPointActor);
	renderer->AddActor(graphActor);


	renderWindow->Render();
	renderWindowInteractor->Start();

	/*
	// Write file
	vtkNew<vtkXMLPolyDataWriter> writer;
	writer->SetFileName("C:\\Users\\cuzi\\Desktop\\Downloads\\filename.vtp");
	writer->SetInputData(intersections_polyData);
	writer->Write();

	vtkNew<vtkXMLUnstructuredGridWriter> writer2;
	writer2->SetFileName("C:\\Users\\cuzi\\Desktop\\Downloads\\hexa.vtu");
	writer2->SetInputData(intersections_uGrid);
	writer2->Write();
	*/
	return EXIT_SUCCESS;
}
