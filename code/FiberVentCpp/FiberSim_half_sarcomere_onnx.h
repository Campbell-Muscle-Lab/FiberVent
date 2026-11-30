#pragma once

/**
/* @file		FiberSim_half_sarcomere_onnx.h
/* @breif		Header file for a FiberSim half-sarcomere ONNX object
/* @author		Ken Campbell
*/

#include <string>

#include "gsl_vector.h"
#include "gsl_matrix.h"

#include "onnx_predictor.h"

#include "onnxruntime_cxx_api.h"

class FiberSim_half_sarcomere;

class FiberSim_half_sarcomere_onnx_data;

class FiberSim_half_sarcomere_onnx
{
public:

    FiberSim_half_sarcomere_onnx(
        FiberSim_half_sarcomere* set_p_parent_fs_hs);

    ~FiberSim_half_sarcomere_onnx();

    // Variables

    string onnx_model_file_string;

    FiberSim_half_sarcomere* p_parent_fs_hs;

    FiberSim_half_sarcomere_onnx_data* p_fs_hs_onnx_data_predictor;

	FiberSim_half_sarcomere_onnx_data* p_fs_hs_onnx_data_predicted;

    gsl_matrix_float* gsl_predictor;
    gsl_matrix_float* gsl_predicted;

    OnnxPredictor* p_onnx;



    // Other functions
    void change_predictor(string mode_string);

    void predict(void);

    void display_matrix(gsl_matrix_float* p_m);
};