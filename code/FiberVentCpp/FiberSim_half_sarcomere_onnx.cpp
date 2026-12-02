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

#include "gsl_vector.h"
#include "gsl_matrix.h"

#include "cmv_model.h"
#include "FiberSim_model.h"

#include "muscle.h"
#include "FiberSim_muscle.h"

#include "membranes.h"

#include "FiberSim_half_sarcomere.h"
#include "FiberSim_half_sarcomere_onnx.h"
#include "FiberSim_half_sarcomere_onnx_data.h"

#include "FiberSim_kinetic_scheme.h"
#include "FiberSim_m_state.h"
#include "FiberSim_transition.h"

#include "onnx_predictor.h"

#include "global_definitions.h"

#include "onnxruntime_cxx_api.h"

// Constructor
FiberSim_half_sarcomere_onnx::FiberSim_half_sarcomere_onnx(
	FiberSim_half_sarcomere* set_p_parent_fs_hs)
{
	//! Constructor
	
	// Variables
	size_t batch_size = 1;

	// Code

	printf("FiberSim_half_sarcomere_onnx constructor\n");
	
	// Set the pointer to the parent half-sarcomere
	p_parent_fs_hs = set_p_parent_fs_hs;

	// Get the onnx_model_file
	onnx_model_file_string = p_parent_fs_hs->p_parent_fs_muscle->p_parent_muscle->p_cmv_model->
		p_fs_model->onnx_model_file_string;

	// Set more pointers
	p_fs_hs_onnx_data_predictor = p_parent_fs_hs->p_fs_model->p_fs_hs_onnx_data_predictor;
	p_fs_hs_onnx_data_predicted = p_parent_fs_hs->p_fs_model->p_fs_hs_onnx_data_predicted;

	// Deduce size of and allocate matrixes
	size_t predictor_entries = p_fs_hs_onnx_data_predictor->no_of_time_points *
		p_fs_hs_onnx_data_predictor->no_of_fields;
	gsl_predictor = gsl_matrix_float_alloc(batch_size, predictor_entries);

	size_t predicted_entries = p_fs_hs_onnx_data_predicted->no_of_time_points *
		p_fs_hs_onnx_data_predicted->no_of_fields;
	gsl_predicted = gsl_matrix_float_alloc(batch_size, predicted_entries);

	// Assign the predictor
	printf("Launching onnx model: %s\n", onnx_model_file_string.c_str());
	p_onnx = new OnnxPredictor(onnx_model_file_string, 0);
}

// Destructor
FiberSim_half_sarcomere_onnx::~FiberSim_half_sarcomere_onnx()
{
	//! Destructor
	// Code

	gsl_matrix_float_free(gsl_predictor);
	gsl_matrix_float_free(gsl_predicted);

	// Delete the predictor
	delete p_onnx;
}

// Other functions
void FiberSim_half_sarcomere_onnx::change_predictor(string update_mode)
{
	//! Code updates the predictors matrix
	
	// Variables
	double temp_double;				// pointer to a double

	size_t batch_size = 1;			// number of predictions to make at a time

	// Code
	for (size_t i = 0; i < p_fs_hs_onnx_data_predictor->no_of_fields; i++)
	{
		string fs = p_fs_hs_onnx_data_predictor->field_names[i];

		temp_double = GSL_NAN;

		if (fs == "hs_force")
		{
			temp_double = p_parent_fs_hs->hs_force;
		}
		else if (fs == "m_force")
		{
			temp_double = p_parent_fs_hs->p_parent_fs_muscle->fs_m_stress;
		}
		else if (fs == "hs_length")
		{
			temp_double = p_parent_fs_hs->hs_length;
		}
		else if (fs == "m_length")
		{
			temp_double = p_parent_fs_hs->p_parent_fs_muscle->fs_m_length;
		}
		else if (fs == "hs_pCa")
		{
			double Ca = p_parent_fs_hs->p_parent_fs_muscle->p_parent_muscle->p_membranes->memb_Ca_cytosol;
			if (Ca == 0.0)
				temp_double = 8.0;
			else
				temp_double = -log10(p_parent_fs_hs->p_parent_fs_muscle->p_parent_muscle->p_membranes->memb_Ca_cytosol);

		}
		else if (fs == "a_k_on")
		{
			temp_double = p_parent_fs_hs->a_k_on;
		}
		else if (fs == "m_kinetics_1_1_1_1")
		{
			temp_double = gsl_vector_get(
				p_parent_fs_hs->p_m_scheme[0]->p_m_states[0]->p_transitions[0]->rate_parameters, 0);
		}

		if (gsl_isnan(temp_double))
		{
			printf("mode: %s string: %s\n", update_mode.c_str(), fs.c_str());
			printf("FS_hs_onnx::change_predictors(): Error - temp_double not assigned\n");
			exit(1);
		}

		// Convert to float and apply normalization
		float temp_float = (float)temp_double;

		/*temp_float = (temp_float -
					gsl_vector_float_get(p_fs_hs_onnx_data_predictor->gsl_norm_means, i)) /
			(gsl_vector_float_get(p_fs_hs_onnx_data_predictor->gsl_norm_stds, i) +
				GSL_FLT_EPSILON);*/

		// Now make the adjustments
		if (update_mode == "initialize")
		{
			// Update all the entries
			for (size_t r = 0; r < batch_size; r++)
			{
				for (size_t j = 0; j < p_fs_hs_onnx_data_predictor->no_of_time_points; j++)
				{
					size_t c = (j * p_fs_hs_onnx_data_predictor->no_of_fields) + i;

					gsl_matrix_float_set(gsl_predictor, r, c, temp_float);
				}
			}
		}
		else if (update_mode == "shift")
		{
			// Shift the entries one time to the left
			for (size_t r = 0; r < batch_size; r++)
			{
				for (size_t j = 0; j < (p_fs_hs_onnx_data_predictor->no_of_time_points-1); j++)
				{
					size_t new_c = (j * p_fs_hs_onnx_data_predictor->no_of_fields) + i;
					size_t old_c = new_c + p_fs_hs_onnx_data_predictor->no_of_fields;

					gsl_matrix_float_set(gsl_predictor, r, new_c,
						gsl_matrix_float_get(gsl_predictor, r, old_c));
				}
			}
		}
		else if (update_mode == "update")
		{
			// Update the last entry for each variable
			// Update all the entries
			for (size_t r = 0; r < batch_size; r++)
			{
				size_t c = ((p_fs_hs_onnx_data_predictor->no_of_time_points - 1) *
								p_fs_hs_onnx_data_predictor->no_of_fields) + i;

				gsl_matrix_float_set(gsl_predictor, r, c, temp_float);
			}
		}
	}
}

void FiberSim_half_sarcomere_onnx::predict()
{
	//! Updates the prediction
	
	// Variables

	// Code

	// Make the prediction in onnx
	p_onnx->predict(gsl_predictor, gsl_predicted);

	//// Apply the correction
	//for (size_t r = 0; r < gsl_predicted->size1; r++)
	//{
	//	for (size_t i = 0; i < p_fs_hs_onnx_data_predicted->no_of_fields; i++)
	//	{
	//		for (size_t j = 0; j < p_fs_hs_onnx_data_predicted->no_of_time_points; j++)
	//		{
	//			size_t c = (j * p_fs_hs_onnx_data_predicted->no_of_fields) + i;

	//			float temp = gsl_matrix_float_get(gsl_predicted, r, c);

	//			temp = (temp * gsl_vector_float_get(p_fs_hs_onnx_data_predictor->gsl_norm_stds, i)) +
	//				gsl_vector_float_get(p_fs_hs_onnx_data_predictor->gsl_norm_means, i);

	//			// Reassign
	//			gsl_matrix_float_set(gsl_predicted, r, c, temp);
	//		}
	//	}
	//}
}

void FiberSim_half_sarcomere_onnx::display_matrix(gsl_matrix_float* p_m)
{
	//! Displays a matrix
	
	// Variables

	// Code

	for (size_t r = 0; r < p_m->size1; r++)
	{
		for (size_t c = 0; c < p_m->size2; c++)
		{
			printf("%.3g  ", gsl_matrix_float_get(p_m, r, c));
		}
		printf("\n");
	}
}
