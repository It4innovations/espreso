
#include "gpu/operations/trsm_dcsx_ddny_ddny.h"

#include "basis/utilities/stacktimer.h"
#include "wrappers/cuda/operations/w_cusparse_trsm_dcsx_ddny_ddny.h"
#include "wrappers/rocm/operations/w_rocsparse_trsm_dcsx_ddny_ddny.h"
#include "wrappers/oneapi/operations/w_onesparse_trsm_dcsx_ddny_ddny.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
std::unique_ptr<trsm_dcsx_ddny_ddny<T,I>> trsm_dcsx_ddny_ddny<T,I>::make()
{
    // feel free to make this runtime ifs based on ecf or env
    #ifdef ESPRESO_USE_WRAPPER_GPU_CUDA
        return std::make_unique<w_cusparse_trsm_dcsx_ddny_ddny<T,I>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ROCM
        return std::make_unique<w_rocsparse_trsm_dcsx_ddny_ddny<T,I>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ONEAPI
        return std::make_unique<w_onesparse_trsm_dcsx_ddny_ddny<T,I>>();
    #endif
    eslog::error("wrapper for trsm_dcsx_ddny_ddny not available\n");
}



template<typename T, typename I>
char trsm_dcsx_ddny_ddny<T,I>::get_native_place()
{
    return this->internal_get_native_place();
}



template<typename T, typename I>
void trsm_dcsx_ddny_ddny<T,I>::set_handles(gpu::spblas::handle handle_spblas_)
{
    if(called_set_handles) eslog::error("handles are already set\n");

    handle_spblas = handle_spblas_;

    called_set_handles = true;
}



template<typename T, typename I>
void trsm_dcsx_ddny_ddny<T,I>::set_matrix_A(MatrixCsxView_new<T,I> * A_)
{
    if(!called_set_handles) eslog::error("handles are not set\n");
    if(A != nullptr) eslog::error("matrix A is already set\n");
    if(A_ == nullptr) eslog::error("A cannot be nullptr\n");

    A = A_;
}



template<typename T, typename I>
void trsm_dcsx_ddny_ddny<T,I>::set_matrix_X(MatrixDenseView_new<T> * X_)
{
    if(!called_set_handles) eslog::error("handles are not set\n");
    if(X != nullptr) eslog::error("matrix X is already set\n");
    if(X_ == nullptr) eslog::error("X cannot be nullptr\n");

    X = X_;
}



template<typename T, typename I>
void trsm_dcsx_ddny_ddny<T,I>::set_matrix_B(MatrixDenseView_new<T> * B_)
{
    if(!called_set_handles) eslog::error("handles are not set\n");
    if(B != nullptr) eslog::error("matrix B is already set\n");
    if(B_ == nullptr) eslog::error("B cannot be nullptr\n");

    B = B_;
}



template<typename T, typename I>
void trsm_dcsx_ddny_ddny<T,I>::preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    stacktimer::push("trsm_dcsx_ddny_ddny::preprocess_submit");

    if(!called_set_handles) eslog::error("handles are not set\n");
    if(called_preprocess) eslog::error("preprocess has already been called\n");
    if(A == nullptr) eslog::error("matrix A is not set\n");
    if(X == nullptr) eslog::error("matrix B is not set\n");
    if(B == nullptr) eslog::error("matrix C is not set\n");
    if(!A->ator->is_data_accessible_gpu()) eslog::error("matrix A must be gpu-accessible\n");
    if(!X->ator->is_data_accessible_gpu()) eslog::error("matrix X must be gpu-accessible\n");
    if(!B->ator->is_data_accessible_gpu()) eslog::error("matrix B must be gpu-accessible\n");
    if(A->nrows != A->ncols) eslog::error("matrix A is not square\n");
    if(X->nrows != B->nrows || X->ncols != B->ncols) eslog::error("X and B matrix sizes dont match\n");
    if(X->order != B->order) eslog::error("X and B order does not match\n");
    if(A->nrows != B->nrows) eslog::error("incompatible matrices\n");
    if(A->prop.uplo != 'L' && A->prop.uplo != 'U') eslog::error("matrix A has wrong uplo\n");

    place = ((X == B) ? 'I' : 'O');

    this->internal_preprocess_submit(q, ator_persistent, ator_tmp_preprocess);

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T, typename I>
size_t trsm_dcsx_ddny_ddny<T,I>::get_wss_tmp_perform()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return wss_tmp_perform;
}



template<typename T, typename I>
void trsm_dcsx_ddny_ddny<T,I>::perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    stacktimer::push("trsm_dcsx_ddny_ddny::perform_submit");

    if(!called_preprocess) eslog::error("preprocess has not been called\n");
    if(ator_tmp_perform->get_capacity() < wss_tmp_perform) eslog::error("insufficient tmp allocator capacity\n");

    this->internal_perform_submit(q, ator_tmp_perform);

    stacktimer::pop();
}



#define INSTANTIATE_T_I(T,I) \
template class trsm_dcsx_ddny_ddny<T,I>;

    #define INSTANTIATE_T(T) \
    INSTANTIATE_T_I(T,int32_t) \
    /* INSTANTIATE_T_I(T,int64_t) */

        #define INSTANTIATE \
        /* INSTANTIATE_T(float) */ \
        INSTANTIATE_T(double) \
        /* INSTANTIATE_T(std::complex<float>) */ \
        INSTANTIATE_T(std::complex<double>)

            INSTANTIATE

        #undef INSTANTIATE
    #undef INSTANTIATE_T
#undef INSTANTIATE_T_I



}
}
}
