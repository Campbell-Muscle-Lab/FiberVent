// onnx_predictor.cpp

#include "onnx_predictor.h"

#include <onnxruntime_cxx_api.h>

#include <array>
#include <cstring>
#include <stdexcept>
#include <vector>

#ifdef _WIN32
#include <filesystem>
#endif

namespace {

// ONNX Runtime recommends a single Ort::Env per process. It is shared by every
// OnnxPredictor and lives until the program exits.
Ort::Env& shared_env()
{
    static Ort::Env env(ORT_LOGGING_LEVEL_WARNING, "OnnxPredictor");
    return env;
}

} // namespace

// ---------------------------------------------------------------------------
// Implementation (all ONNX Runtime objects live here)
// ---------------------------------------------------------------------------
struct OnnxPredictor::Impl {
    Ort::Session    session{nullptr};
    Ort::MemoryInfo mem_info{nullptr};
    std::string     input_name;
    std::string     output_name;
    std::size_t     n_features = 0;
    std::size_t     n_outputs  = 0;

    Impl(const std::string& model_path, int num_threads)
    {
        Ort::SessionOptions opts;
        opts.SetIntraOpNumThreads(num_threads);
        opts.SetGraphOptimizationLevel(GraphOptimizationLevel::ORT_ENABLE_ALL);

#ifdef _WIN32
        const std::wstring wpath = std::filesystem::path(model_path).wstring();
        session = Ort::Session(shared_env(), wpath.c_str(), opts);
#else
        session = Ort::Session(shared_env(), model_path.c_str(), opts);
#endif

        mem_info = Ort::MemoryInfo::CreateCpu(OrtArenaAllocator, OrtMemTypeDefault);

        Ort::AllocatorWithDefaultOptions alloc;
        input_name  = session.GetInputNameAllocated(0, alloc).get();   // "input"
        output_name = session.GetOutputNameAllocated(0, alloc).get();  // "fcOut_Add"

        const auto in_shape  = session.GetInputTypeInfo(0).GetTensorTypeAndShapeInfo().GetShape();
        const auto out_shape = session.GetOutputTypeInfo(0).GetTensorTypeAndShapeInfo().GetShape();
        if (in_shape.size() != 2 || out_shape.size() != 2)
            throw std::runtime_error("OnnxPredictor: expected 2-D input and output tensors");
        n_features = static_cast<std::size_t>(in_shape[1]);   // 10
        n_outputs  = static_cast<std::size_t>(out_shape[1]);  // 1
    }
};

// ---------------------------------------------------------------------------
// Construction / destruction
// ---------------------------------------------------------------------------
OnnxPredictor::OnnxPredictor(const std::string& model_path, int num_threads)
{
    try {
        impl_ = std::make_unique<Impl>(model_path, num_threads);
    } catch (const Ort::Exception& e) {
        throw std::runtime_error("OnnxPredictor: failed to load '" + model_path + "': " + e.what());
    }
}

OnnxPredictor::~OnnxPredictor()
{
    close();
}

OnnxPredictor::OnnxPredictor(OnnxPredictor&&) noexcept = default;
OnnxPredictor& OnnxPredictor::operator=(OnnxPredictor&&) noexcept = default;

void OnnxPredictor::close() noexcept
{
    impl_.reset();   // destroys the Ort::Session, releasing the model
}

bool OnnxPredictor::is_open() const noexcept
{
    return impl_ != nullptr;
}

std::size_t OnnxPredictor::n_features() const
{
    if (!impl_) throw std::logic_error("OnnxPredictor: session is closed");
    return impl_->n_features;
}

std::size_t OnnxPredictor::n_outputs() const
{
    if (!impl_) throw std::logic_error("OnnxPredictor: session is closed");
    return impl_->n_outputs;
}

// ---------------------------------------------------------------------------
// Inference
// ---------------------------------------------------------------------------
void OnnxPredictor::predict(const gsl_matrix_float* X, gsl_matrix_float* Y) const
{
    if (!impl_) throw std::logic_error("OnnxPredictor: session is closed");
    if (!X || !Y) throw std::invalid_argument("OnnxPredictor: null matrix");

    const std::size_t nf = impl_->n_features;
    const std::size_t no = impl_->n_outputs;
    const std::size_t N  = X->size1;

    if (X->size2 != nf)
        throw std::invalid_argument("OnnxPredictor: input must have " + std::to_string(nf) + " columns");
    if (Y->size1 != N || Y->size2 != no)
        throw std::invalid_argument("OnnxPredictor: output must be " + std::to_string(N) +
                                    " x " + std::to_string(no));
    if (N == 0) return;

    // gsl_matrix_float is row-major but rows may be padded (tda > size2, e.g. a
    // submatrix view). Use the data directly if contiguous, otherwise copy.
    // The buffer is local so predict() stays thread-safe.
    std::vector<float> buf;
    const float* in_ptr = X->data;
    if (X->tda != nf) {
        buf.resize(N * nf);
        for (std::size_t i = 0; i < N; ++i)
            std::memcpy(&buf[i * nf], X->data + i * X->tda, nf * sizeof(float));
        in_ptr = buf.data();
    }

    const std::array<int64_t, 2> shape{static_cast<int64_t>(N), static_cast<int64_t>(nf)};

    try {
        Ort::Value input = Ort::Value::CreateTensor<float>(
            impl_->mem_info, const_cast<float*>(in_ptr), N * nf, shape.data(), shape.size());

        const char* in_names[]  = {impl_->input_name.c_str()};
        const char* out_names[] = {impl_->output_name.c_str()};

        auto outputs = impl_->session.Run(Ort::RunOptions{nullptr},
                                          in_names, &input, 1, out_names, 1);

        const float* out = outputs[0].GetTensorData<float>();
        for (std::size_t i = 0; i < N; ++i)
            for (std::size_t j = 0; j < no; ++j)
                gsl_matrix_float_set(Y, i, j, out[i * no + j]);
    } catch (const Ort::Exception& e) {
        throw std::runtime_error(std::string("OnnxPredictor: inference failed: ") + e.what());
    }
}

gsl_matrix_float* OnnxPredictor::predict(const gsl_matrix_float* X) const
{
    if (!impl_) throw std::logic_error("OnnxPredictor: session is closed");
    if (!X) throw std::invalid_argument("OnnxPredictor: null matrix");

    gsl_matrix_float* Y = gsl_matrix_float_alloc(X->size1, impl_->n_outputs);
    try {
        predict(X, Y);
    } catch (...) {
        gsl_matrix_float_free(Y);
        throw;
    }
    return Y;
}
