/**
/* @file		FiberSim_half_sarcomere_onnx.cpp
/* @brief		Source file for a FiberSim_half_sarcomere object
/* @author		Ken Campbell
*/


#include <cstdio>
#include <chrono>
#include <iostream>
#include <regex>
#include <string>

#include <math.h>


#include "FiberSim_model.h"

#include "FiberSim_half_sarcomere.h"
#include "FiberSim_half_sarcomere_onnx.h"
#include "FiberSim_half_sarcomere_onnx_data.h"

#include "global_definitions.h"

#include "onnxruntime_cxx_api.h"

// Constructor
FiberSim_half_sarcomere_onnx::FiberSim_half_sarcomere_onnx(
	FiberSim_half_sarcomere* set_p_parent_fs_hs)
{
	//! Constructor
	// Code

	printf("FiberSim_half_sarcomere_onnx constructor\n");
	
	// Set the pointer to the parent half-sarcomere
	p_parent_fs_hs = set_p_parent_fs_hs;

	// Set more pointers
	p_fs_hs_onnx_data_predictor = p_parent_fs_hs->p_fs_model->p_fs_hs_onnx_data_predictor;
	p_fs_hs_onnx_data_predicted = p_parent_fs_hs->p_fs_model->p_fs_hs_onnx_data_predicted;



	// Check
	for (size_t i = 0; i < p_fs_hs_onnx_data_predictor->field_names.size(); i++)
	{
		printf("fn[%i]: %s\n", i, p_fs_hs_onnx_data_predictor->field_names[i].c_str());
	}
	printf("time_points: %i\n", p_fs_hs_onnx_data_predictor->no_of_time_points);

	printf("last std: %g\n", gsl_vector_float_get(p_fs_hs_onnx_data_predictor->gsl_norm_stds,
		p_fs_hs_onnx_data_predictor->no_of_fields - 1));

	exit(1);

}

// Destructor
FiberSim_half_sarcomere_onnx::~FiberSim_half_sarcomere_onnx()
{
	//! Destructor
	// Code
}