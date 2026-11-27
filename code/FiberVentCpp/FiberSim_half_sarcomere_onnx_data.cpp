/**
/* @file		FiberSim_half_sarcomere_onnx_data.cpp
/* @brief		Source file for a FiberSim_half_sarcomere_onnx_data object
/* @author		Ken Campbell
*/

#include <stdio.h>

#include <vector>

#include "FiberSim_half_sarcomere_onnx_data.h"

#include "JSON_functions.h"

#include "rapidjson\document.h"
#include "rapidjson\filereadstream.h"

FiberSim_half_sarcomere_onnx_data::FiberSim_half_sarcomere_onnx_data(const rapidjson::Value& doc)
{
	// Implementation for constructor

	printf("FiberSim_half_sarcomere_onnx constructor_data\n");

	// Check for the field-names array
	if (JSON_functions::check_JSON_member_exists(doc, "field_names"))
	{
		const rapidjson::Value& fn_array = doc["field_names"];

		no_of_fields = fn_array.Size();

		for (rapidjson::SizeType i = 0; i < no_of_fields; i++)
		{
			field_names.push_back(fn_array[i].GetString());
		}
	}

	// Check for the number of time-points
	if (JSON_functions::check_JSON_member_exists(doc, "no_of_time_points"))
	{
		no_of_time_points = doc["no_of_time_points"].GetInt();
	}

	// Fill in the means and stds for normalization

	gsl_norm_means = gsl_vector_float_alloc(no_of_fields);
	gsl_norm_stds = gsl_vector_float_alloc(no_of_fields);

	JSON_functions::check_JSON_member_array(doc, "norm_means");
	const rapidjson::Value& val_array = doc["norm_means"];
	for (rapidjson::SizeType i = 0; i < no_of_fields ; i++)
	{
		gsl_vector_float_set(gsl_norm_means, i, (float)val_array[i].GetDouble());
	}

	JSON_functions::check_JSON_member_array(doc, "norm_stds");
	const rapidjson::Value& val_array2 = doc["norm_stds"];
	for (rapidjson::SizeType i = 0; i < no_of_fields ; i++)
	{
		gsl_vector_float_set(gsl_norm_stds, i, (float)val_array2[i].GetDouble());
	}
}

FiberSim_half_sarcomere_onnx_data::~FiberSim_half_sarcomere_onnx_data()
{
	// Implementation for destructor

	// Delete vectors
	gsl_vector_float_free(gsl_norm_means);
	gsl_vector_float_free(gsl_norm_stds);
}