
#include "gpu/operations/lincomb_ddnx_ddnx_ddnx.h"

#include "basis/utilities/stacktimer.h"
#include "wrappers/cuda/operations/w_cuda_lincomb_ddnx_ddnx_ddnx.h"
#include "wrappers/rocm/operations/w_rocm_lincomb_ddnx_ddnx_ddnx.h"
#include "wrappers/oneapi/operations/w_oneapi_lincomb_ddnx_ddnx_ddnx.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
std::unique_ptr<lincomb_ddnx_ddnx_ddnx<T>> lincomb_ddnx_ddnx_ddnx<T>::make()
{
    #ifdef ESPRESO_USE_WRAPPER_GPU_CUDA
        return std::make_unique<w_cuda_lincomb_ddnx_ddnx_ddnx<T>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ROCM
        return std::make_unique<w_rocm_lincomb_ddnx_ddnx_ddnx<T>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ONEAPI
        return std::make_unique<w_oneapi_lincomb_ddnx_ddnx_ddnx<T>>();
    #endif
    eslog::error("wrapper for lincomb_ddnx_ddnx_ddnx not available\n");
}



template<typename T>
void lincomb_ddnx_ddnx_ddnx<T>::set_matrix_X(MatrixDenseView_new<T> * X_)
{
    if(X != nullptr) eslog::error("matrix X is already set\n");

    X = X_;
}



template<typename T>
void lincomb_ddnx_ddnx_ddnx<T>::set_matrix_A(MatrixDenseView_new<T> * A_)
{
    if(A != nullptr) eslog::error("matrix A is already set\n");

    A = A_;
}



template<typename T>
void lincomb_ddnx_ddnx_ddnx<T>::set_matrix_B(MatrixDenseView_new<T> * B_)
{
    if(B != nullptr) eslog::error("matrix B is already set\n");

    B = B_;
}



template<typename T>
void lincomb_ddnx_ddnx_ddnx<T>::set_coefficients(T alpha_, T beta_)
{
    alpha = alpha_;
    beta = beta_;
}



template<typename T>
void lincomb_ddnx_ddnx_ddnx<T>::perform_submit(gpu::mgm::queue & q)
{
    stacktimer::push("lincomb_ddnx_ddnx_ddnx::perform_submit");

    if(X == nullptr) eslog::error("matrix X is not set");
    if(A == nullptr && alpha != T{0}) eslog::error("A can be nullptr only if alpha is zero\n");
    if(B == nullptr && beta != T{0}) eslog::error("B can be nullptr only if beta is zero\n");
    if(A != nullptr && (A->nrows != X->nrows || A->ncols != X->ncols)) eslog::error("size of A does not match X\n");
    if(B != nullptr && (B->nrows != X->nrows || B->ncols != X->ncols)) eslog::error("size of B does not match X\n");
    if(A != nullptr && A->order != X->order) eslog::error("order of A does not match X\n");
    if(B != nullptr && B->order != X->order) eslog::error("order of B does not match X\n");
    if(A != nullptr && A->prop.uplo != X->prop.uplo) eslog::error("uplo of A does not match X\n");
    if(B != nullptr && B->prop.uplo != X->prop.uplo) eslog::error("uplo of B does not match X\n");

    this->internal_perform_submit(q);

    stacktimer::pop();
}



template<typename T>
void lincomb_ddnx_ddnx_ddnx<T>::submit_all(gpu::mgm::queue & q, MatrixDenseView_new<T> * X, T alpha, MatrixDenseView_new<T> * A, T beta, MatrixDenseView_new<T> * B)
{
    std::unique_ptr<lincomb_ddnx_ddnx_ddnx<T>> instance = lincomb_ddnx_ddnx_ddnx<T>::make();
    instance->set_matrix_X(X);
    instance->set_matrix_A(A);
    instance->set_matrix_B(B);
    instance->set_coefficients(alpha, beta);
    instance->perform_submit(q);
}



#define INSTANTIATE_T(T) \
template class lincomb_ddnx_ddnx_ddnx<T>;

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
