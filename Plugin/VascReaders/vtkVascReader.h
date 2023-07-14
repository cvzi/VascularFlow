// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef vtkVascReader_h
#define vtkVascReader_h
// Gives access to macros for communication with the UI
#include "vtkFiltersCoreModule.h"
#include "vtkUnstructuredGridAlgorithm.h"
#include "vtkDataArraySelection.h"
#include "vtkCallbackCommand.h"
#include "vtkCommand.h"

#include "myTypes.h"
#include "NodeData.h"
#include "VascCache.h"
#include "hdf5.h"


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

	vtkSetMacro(MaxOctreeLevelsToDisplay, int);
	vtkGetMacro(MaxOctreeLevelsToDisplay, int);

	vtkSetMacro(ShowEdgesLevel, int);
	vtkGetMacro(ShowEdgesLevel, int);

	vtkSetMacro(ShowEdgesEnabled, int);
	vtkGetMacro(ShowEdgesEnabled, int);

	vtkSetMacro(Length, double);
	vtkGetMacro(Length, double);
	vtkSetMacro(LengthInfo, double);
	vtkGetMacro(LengthInfo, double);
	vtkSetMacro(MainIterations, int);
	vtkGetMacro(MainIterations, int);

	vtkSetVector2Macro(ScalarRange, double);
	vtkGetVector2Macro(ScalarRange, double);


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
	// Performs the isotropic remeshing algorithm and fills the output object here.
	int RequestData(vtkInformation*, vtkInformationVector**, vtkInformationVector*)override;
	// Specifies the type of the output object.
	int FillOutputPortInformation(int, vtkInformation* info)override;

protected:
	vtkVascReader();
	~vtkVascReader();

	// Computes the bbox's diagonal length to set the default target edge length.
	int RequestInformation(vtkInformation*, vtkInformationVector**, vtkInformationVector*);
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

	int ShowEdgesLevel;
	int ShowEdgesEnabled;
	double Length;
	double LengthInfo;
	double ScalarRange[2] = { 0.0, 0.5 };
	int MainIterations;
	VascCache Cache;
	static std::mutex node_data_map_mutex;

	void UpdateFileName(char*);
	void UpdateBucketSize(int);


	float* read_healthy_flow(hid_t file);
	float* read_damaged_flow(hid_t file);
	float* read_damaged_radii(hid_t file);


// Not implemented
	vtkVascReader(const vtkVascReader&);
	void operator=(const vtkVascReader&);
};



#endif
