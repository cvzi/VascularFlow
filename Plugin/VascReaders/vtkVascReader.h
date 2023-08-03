// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef vtkVascReader_h
#define vtkVascReader_h
#include <vtkFiltersCoreModule.h>
#include <vtkUnstructuredGridAlgorithm.h>
#include <vtkDataArraySelection.h>
#include <vtkCallbackCommand.h>
#include <vtkCommand.h>
#include <vtkNew.h>
#include <vtkPolyData.h>
#include <vtk_hdf5.h>

#include "myTypes.h"
#include "NodeData.h"
#include "VascCache.h"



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

	vtkSetMacro(ScalarFilterEnabled, int);
	vtkGetMacro(ScalarFilterEnabled, int);

	vtkSetMacro(PercentageFilterEnabled, int);
	vtkGetMacro(PercentageFilterEnabled, int);

	vtkSetMacro(ScalarFilterInverted, int);
	vtkGetMacro(ScalarFilterInverted, int);

	vtkSetMacro(MaxOctreeLevelsToDisplay, int);
	vtkGetMacro(MaxOctreeLevelsToDisplay, int);

	vtkSetMacro(ShowEdgesLevel, int);
	vtkGetMacro(ShowEdgesLevel, int);

	vtkSetMacro(ShowEdgesEnabled, int);
	vtkGetMacro(ShowEdgesEnabled, int);

	vtkSetVector2Macro(ScalarRange, double);
	vtkGetVector2Macro(ScalarRange, double);

	vtkSetStringMacro(FakePoint);
	vtkGetStringMacro(FakePoint);


	vtkSetStringMacro(SubtreePoint);
	vtkGetStringMacro(SubtreePoint);
	vtkSetMacro(SubtreeEnabled, int);
	vtkGetMacro(SubtreeEnabled, int);
	vtkSetMacro(SubtreeLevel, int);
	vtkGetMacro(SubtreeLevel, int);

	//@{
	/** Array selector
	 */
	int GetNumberOfScalarSelectionArrays();
	const char* GetScalarSelectionArrayName(int index);
	int GetScalarSelectionArrayStatus(const char* name);
	void SetScalarSelectionArrayStatus(const char* name, int status);

	void DisableAllScalarSelectionArrays();
	void EnableAllScalarSelectionArrays();
	//@}


	// Pipeline functions:
	int CanReadFile(const char* name);
	// Read and compute everything
	int RequestData(vtkInformation*, vtkInformationVector**, vtkInformationVector*)override;
	// Specifies the type of the output object.
	int FillOutputPortInformation(int, vtkInformation* info)override;

protected:
	vtkVascReader();
	~vtkVascReader();

	int RequestInformation(vtkInformation*, vtkInformationVector**, vtkInformationVector*) override;
	// The input file's name.
	char* FileName;


	vtkNew<vtkCallbackCommand> SelectionObserver;
	vtkNew<vtkDataArraySelection> PointDataArraySelection;
	static void SelectionModifiedCallback(vtkObject* caller, unsigned long eid, void* clientdata, void* calldata);

private:
	// Data set by the UI and used by the algorithm
	int BucketSize;
	int MaxOctreeLevelsToDisplay;
	int ScalarFilterEnabled;
	int PercentageFilterEnabled;
	int ScalarFilterInverted;
	int ShowEdgesLevel;
	int ShowEdgesEnabled;
	char* FakePoint;

	char* SubtreePoint;
	int SubtreeLevel;
	int SubtreeEnabled;

	double ScalarRange[2] = { 0.0, 0.5 };
	VascCache Cache;
	static std::mutex node_data_map_mutex;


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


	void UpdateFileName(char*);

	void fakePoint();
	void read_dimensions(hid_t file, hsize_t& rows, hsize_t& cols);
	void read_geometry(hid_t file);
	void read_healthy_flow(hid_t file);
	void read_damaged_flow(hid_t file);
	void read_damaged_radii(hid_t file);


	void addEdgesToPolyData(vtkPolyData* polyData, int showEdgesUntilLevel, int maxOctreeLevelsToDisplay);
	void segmentToVtkPolyLine(const size_t segment_index,
		vtkNew<vtkPoints>& points,
		vtkNew<vtkCellArray>& cells,
		vtkNew<vtkFloatArray>& healthy_radius_array,
		vtkNew<vtkFloatArray>& damaged_radius_array,
		vtkNew<vtkFloatArray>& radius_change_array,
		vtkNew<vtkFloatArray>& healthy_flow_array,
		vtkNew<vtkFloatArray>& damaged_flow_array,
		vtkNew<vtkFloatArray>& flow_change_array,
		vtkNew<vtkFloatArray>& flow_cross_section_change_array);

	void makeVtkOctreeCube(const NodeData* nodeData, const CGAL::Bbox_3& bbox, int depth);

	bool pointFromChars(const char* str, Point& point);


	// Not implemented TODO ?
	vtkVascReader(const vtkVascReader&);
	void operator=(const vtkVascReader&);
};



#endif
