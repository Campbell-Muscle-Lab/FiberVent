#pragma once

/**
/* @file		muscle_onnx.h
/* @breif		Header file for a muscle ONNX object
/* @author		Ken Campbell
*/

#include <string>

#include "gsl_vector.h"
#include "gsl_matrix.h"

#include "muscle.h"

#include "onnx_data.h"

#include "onnx_predictor.h"

#include "onnxruntime_cxx_api.h"

class muscle_onnx
{
public:
	muscle_onnx(
		muscle* set_p_parent_muscle);
	~muscle_onnx();

	// Variables

	muscle* p_parent_m;

	string onnx_model_file_string;

	gsl_matrix_float* gsl_predictor;
	gsl_matrix_float* gsl_predicted;

	onnx_data* p_data_predictor;
	onnx_data* p_data_predicted;

	OnnxPredictor* p_onnx;

	// Other functions
	void change_predictor(string mode_string);

	void predict(void);

	void display_matrix(gsl_matrix_float* p_m);


};
