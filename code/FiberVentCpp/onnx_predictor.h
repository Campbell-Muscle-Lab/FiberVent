// onnx_predictor.h
//
// Wrapper around an ONNX Runtime session for onnx_model.onnx
// (MLP: N x 10 input -> N x 1 output). Input/output are gsl_matrix_float.
//
// The ONNX Runtime session is created in the constructor and released in the
// destructor. ONNX Runtime headers are kept out of this file (pimpl), so the
// rest of your project only needs GSL to include it.
//
// Usage:
//   OnnxPredictor model("onnx_model.onnx");     // session opened
//   gsl_matrix_float* Y = model.predict(X);      // X is N x 10, Y is N x 1
//   ...
//   gsl_matrix_float_free(Y);
//   // session closed when `model` goes out of scope (or call model.close())

#pragma once

#include <gsl/gsl_matrix_float.h>

#include <cstddef>
#include <memory>
#include <string>

class OnnxPredictor {
public:
    // Opens the model and creates the inference session.
    // num_threads = 0 lets ONNX Runtime choose.
    // Throws std::runtime_error if the model cannot be loaded.
    explicit OnnxPredictor(const std::string& model_path, int num_threads = 1);

    // Releases the session.
    ~OnnxPredictor();

    // One session per object: no copying. Moving is allowed, so the predictor
    // can be held in containers or returned from functions.
    OnnxPredictor(const OnnxPredictor&) = delete;
    OnnxPredictor& operator=(const OnnxPredictor&) = delete;
    OnnxPredictor(OnnxPredictor&&) noexcept;
    OnnxPredictor& operator=(OnnxPredictor&&) noexcept;

    // Releases the session early (optional; the destructor does this too).
    // Safe to call more than once. predict() throws after close().
    void close() noexcept;
    bool is_open() const noexcept;

    std::size_t n_features() const;   // 10 for this model
    std::size_t n_outputs() const;    // 1 for this model

    // Writes predictions into pre-allocated Y (X->size1 x n_outputs()).
    // Thread-safe: several threads may call predict() on the same object.
    void predict(const gsl_matrix_float* X, gsl_matrix_float* Y) const;

    // Returns a newly allocated matrix; free it with gsl_matrix_float_free().
    gsl_matrix_float* predict(const gsl_matrix_float* X) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
