#pragma once

/**
/* @file		onnx_data.h
/* @breif		Header file for a onnx_data object
/* @author		Ken Campbell
*/

#include <string>
#include <vector>

#include <gsl_vector.h>

#include "JSON_functions.h"

#include "rapidjson\document.h"
#include "rapidjson\filereadstream.h"


class onnx_data
{
public:

	// Constructor
	onnx_data(const rapidjson::Value& doc);

	// Destructor
	~onnx_data();

	// Variables
	std::vector<std::string> field_names;

	size_t no_of_fields;

	size_t no_of_time_points;
};