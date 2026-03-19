
#include "gpu/operations/hemv_ddnx.h"

#include "basis/utilities/stacktimer.h"
#include "wrappers/cuda/operations/w_cublas_hemv_ddnx.h"
#include "wrappers/rocm/operations/w_rocblas_hemv_ddnx.h"
#include "wrappers/oneapi/operations/w_oneblas_hemv_ddnx.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
std::unique_ptr<hemv_ddnx<T>> hemv_ddnx<T>::make()
{
    #ifdef ESPRESO_USE_WRAPPER_GPU_CUDA
        return std::make_unique<w_cublas_hemv_ddnx<T>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ROCM
        return std::make_unique<w_rocblas_hemv_ddnx<T>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ONEAPI
        return std::make_unique<w_oneblas_hemv_ddnx<T>>();
    #endif
    eslog::error("wrapper for hemv_ddnx not available\n");
}



template<typename T>
void hemv_ddnx<T>::set_handles(gpu::dnblas::handle handle_dnblas_)
{
    if(called_set_handles) eslog::error("handles are already set\n");

    handle_dnblas = handle_dnblas_;

    called_set_handles = true;
}



template<typename T>
void hemv_ddnx<T>::set_matrix_A(MatrixDenseView_new<T> * A_)
{
    if(!called_set_handles) eslog::error("handles are not set\n");
    if(A != nullptr) eslog::error("matrix A is already set\n");
    if(A_ == nullptr) eslog::error("A cannot be nullptr\n");

    A = A_;
}



template<typename T>
void hemv_ddnx<T>::set_vector_x(VectorDenseView_new<T> * x_)
{
    if(!called_set_handles) eslog::error("handles are not set\n");
    if(x != nullptr) eslog::error("vector x is already set\n");
    if(x_ == nullptr) eslog::error("x cannot be nullptr\n");

    x = x_;
}



template<typename T>
void hemv_ddnx<T>::set_vector_y(VectorDenseView_new<T> * y_)
{
    if(!called_set_handles) eslog::error("handles are not set\n");
    if(y != nullptr) eslog::error("vector y is already set\n");
    if(y_ == nullptr) eslog::error("y cannot be nullptr\n");

    y = y_;
}



template<typename T>
void hemv_ddnx<T>::set_coefficients(T alpha_, T beta_)
{
    alpha = alpha_;
    beta = beta_;
}



template<typename T>
void hemv_ddnx<T>::preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    stacktimer::push("hemv_ddnx::preprocess_submit");

    if(!called_set_handles) eslog::error("handles are not set\n");
    if(called_preprocess) eslog::error("preprocess was already called\n");
    if(A == nullptr) eslog::error("matrix A is not set\n");
    if(x == nullptr) eslog::error("vector x is not set\n");
    if(y == nullptr) eslog::error("vector y is not set\n");
    if(!A->ator->is_data_accessible_gpu()) eslog::error("matrix A must be gpu-accessible\n");
    if(!x->ator->is_data_accessible_gpu()) eslog::error("vector x must be gpu-accessible\n");
    if(!y->ator->is_data_accessible_gpu()) eslog::error("vector y must be gpu-accessible\n");
    if(A->nrows != y->size || A->ncols != x->size) eslog::error("incompatible matrix/vector dimensions\n");
    if(!is_hermitian<T>(A->prop.symm)) eslog::error("matrix A is not hermitian\n");

    this->internal_preprocess_submit(q, ator_persistent, ator_tmp_preprocess);

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T>
size_t hemv_ddnx<T>::get_wss_tmp_perform()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return wss_tmp_perform;
}



template<typename T>
void hemv_ddnx<T>::perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    stacktimer::push("hemv_ddnx::perform_submit");

    if(!called_preprocess) eslog::error("preprocess was not called\n");
    if(ator_tmp_perform->get_capacity() < wss_tmp_perform) eslog::error("insufficient tmp allocator capacity\n");

    this->internal_perform_submit(q, ator_tmp_perform);

    stacktimer::pop();
}




#define INSTANTIATE_T(T) \
template class hemv_ddnx<T>;

    #define INSTANTIATE \
    /* INSTANTIATE_T(float) */ \
    INSTANTIATE_T(double) \
    /* INSTANTIATE_T(std::complex<float>) */ \
    INSTANTIATE_T(std::complex<double>)

        INSTANTIATE

    #undef INSTANTIATE
#undef INSTANTIATE_T



}
}
}
