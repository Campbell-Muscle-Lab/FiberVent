#pragma once

/**
/* @file		FiberSim_half_sarcomere_onnx_data.h
/* @breif		Header file for a FiberSim half-sarcomere_onnx_data object
/* @author		Ken Campbell
*/

#include <string>
#include <vector>

#include <gsl_vector.h>

#include "JSON_functions.h"

#include "rapidjson\document.h"
#include "rapidjson\filereadstream.h"


class FiberSim_half_sarcomere_onnx_data
{
public:

	// Constructor
	FiberSim_half_sarcomere_onnx_data(const rapidjson::Value& doc);

	// Destructor
	~FiberSim_half_sarcomere_onnx_data();

	// Variables
	std::vector<std::string> field_names;

	size_t no_of_fields;

	size_t no_of_time_points;

	gsl_vector_float* gsl_norm_means;
	gsl_vector_float* gsl_norm_stds;

};