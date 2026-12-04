/**
/* @file		onnx_data.cpp
/* @brief		Source file for a onnx_data object
/* @author		Ken Campbell
*/

#include <stdio.h>

#include <vector>

#include "onnx_data.h"

#include "JSON_functions.h"

#include "rapidjson\document.h"
#include "rapidjson\filereadstream.h"

onnx_data::onnx_data(const rapidjson::Value& doc)
{
	// Implementation for constructor

	printf("onnx_data constructor\n");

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
}

onnx_data::~onnx_data()
{
	// Implementation for destructor
}