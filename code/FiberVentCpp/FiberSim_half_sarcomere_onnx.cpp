/**
/* @file		FiberSim_half_sarcomere.cpp
/* @brief		Source file for a FiberSim_half_sarcomere object
/* @author		Ken Campbell
*/


#include <cstdio>
#include <chrono>
#include <iostream>
#include <regex>

#include <math.h>

#include "FiberSim_half_sarcomere_onnx.h"
#include "FiberSim_half_sarcomere.h"

#include "global_definitions.h"

// Constructor
FiberSim_half_sarcomere_onnx::FiberSim_half_sarcomere_onnx(
	FiberSim_half_sarcomere* set_p_parent_fs_hs)
{
	//! Constructor
	// Code
	
	// Set the pointer to the parent half-sarcomere
	p_parent_fs_hs = set_p_parent_fs_hs;
}

// Destructor
FiberSim_half_sarcomere_onnx::~FiberSim_half_sarcomere_onnx()
{
	//! Destructor
	// Code
}