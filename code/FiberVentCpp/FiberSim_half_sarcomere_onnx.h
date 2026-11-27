#pragma once

/**
/* @file		FiberSim_half_sarcomere_onnx.h
/* @breif		Header file for a FiberSim half-sarcomere ONNX object
/* @author		Ken Campbell
*/

class FiberSim_half_sarcomere;

class FiberSim_half_sarcomere_onnx_data;

class FiberSim_half_sarcomere_onnx
{
public:

    FiberSim_half_sarcomere_onnx(
        FiberSim_half_sarcomere* set_p_parent_fs_hs);

    ~FiberSim_half_sarcomere_onnx();

    // Variables

    FiberSim_half_sarcomere* p_parent_fs_hs;

    FiberSim_half_sarcomere_onnx_data* p_fs_hs_onnx_data_predictor;

	FiberSim_half_sarcomere_onnx_data* p_fs_hs_onnx_data_predicted;


};