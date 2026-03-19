
#include "gpu/operations/trsm_ddnx_ddny.h"

#include "basis/utilities/stacktimer.h"
#include "wrappers/cuda/operations/w_cublas_trsm_ddnx_ddny.h"
#include "wrappers/rocm/operations/w_rocblas_trsm_ddnx_ddny.h"
#include "wrappers/oneapi/operations/w_oneblas_trsm_ddnx_ddny.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
std::unique_ptr<trsm_ddnx_ddny<T>> trsm_ddnx_ddny<T>::make()
{
    #ifdef ESPRESO_USE_WRAPPER_GPU_CUDA
        return std::make_unique<w_cublas_trsm_ddnx_ddny<T>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ROCM
        return std::make_unique<w_rocblas_trsm_ddnx_ddny<T>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ONEAPI
        return std::make_unique<w_oneblas_trsm_ddnx_ddny<T>>();
    #endif
    eslog::error("wrapper for trsm_ddnx_ddny not available\n");
}



template<typename T>
void trsm_ddnx_ddny<T>::set_handles(gpu::dnblas::handle handle_dnblas_)
{
    if(called_set_handles) eslog::error("handles are already set\n");

    handle_dnblas = handle_dnblas_;

    called_set_handles = true;
}



template<typename T>
void trsm_ddnx_ddny<T>::set_matrix_A(MatrixDenseView_new<T> * A_)
{
    if(!called_set_handles) eslog::error("handles are not set\n");
    if(A != nullptr) eslog::error("matrix A is already set\n");
    if(A_ == nullptr) eslog::error("A cannot be nullptr\n");

    A = A_;
}



template<typename T>
void trsm_ddnx_ddny<T>::set_matrix_X(MatrixDenseView_new<T> * X_)
{
    if(!called_set_handles) eslog::error("handles are not set\n");
    if(X != nullptr) eslog::error("matrix X is already set\n");
    if(X_ == nullptr) eslog::error("X cannot be nullptr\n");

    X = X_;
}



template<typename T>
void trsm_ddnx_ddny<T>::preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    stacktimer::push("trsm_ddnx_ddny::preprocess_submit");

    if(!called_set_handles) eslog::error("handles are not set\n");
    if(called_preprocess) eslog::error("preprocess was already called\n");
    if(A == nullptr) eslog::error("matrix A is not set\n");
    if(X == nullptr) eslog::error("matrix X is not set\n");
    if(!A->ator->is_data_accessible_gpu()) eslog::error("matrix A must be gpu-accessible\n");
    if(!X->ator->is_data_accessible_gpu()) eslog::error("matrix X must be gpu-accessible\n");
    if(A->nrows != A->ncols) eslog::error("matrix A is not square\n");
    if(A->nrows != X->nrows) eslog::error("incompatible matrices\n");
    if(A->prop.uplo != 'L' && A->prop.uplo != 'U') eslog::error("invalid matrix A uplo\n");

    this->internal_preprocess_submit(q, ator_persistent, ator_tmp_preprocess);

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T>
size_t trsm_ddnx_ddny<T>::get_wss_tmp_perform()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return wss_tmp_perform;
}



template<typename T>
void trsm_ddnx_ddny<T>::perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    stacktimer::push("trsm_ddnx_ddny::perform_submit");

    if(!called_preprocess) eslog::error("preprocess was not called\n");
    if(ator_tmp_perform->get_capacity() < wss_tmp_perform) eslog::error("insufficient tmp allocator capacity\n");

    this->internal_perform_submit(q, ator_tmp_perform);

    stacktimer::pop();
}



#define INSTANTIATE_T(T) \
template class trsm_ddnx_ddny<T>;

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
