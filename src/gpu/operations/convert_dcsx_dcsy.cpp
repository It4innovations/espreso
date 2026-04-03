
#include "gpu/operations/convert_dcsx_dcsy.h"

#include "basis/utilities/stacktimer.h"
#include "wrappers/cuda/operations/w_cuda_convert_dcsx_dcsy.h"
#include "wrappers/rocm/operations/w_rocm_convert_dcsx_dcsy.h"
#include "wrappers/oneapi/operations/w_oneapi_convert_dcsx_dcsy.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
std::unique_ptr<convert_dcsx_dcsy<T,I>> convert_dcsx_dcsy<T,I>::make()
{
    // feel free to make this runtime ifs based on ecf or env
    #ifdef ESPRESO_USE_WRAPPER_GPU_CUDA
        return std::make_unique<w_cuda_convert_dcsx_dcsy<T,I>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ROCM
        return std::make_unique<w_rocm_convert_dcsx_dcsy<T,I>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ONEAPI
        return std::make_unique<w_oneapi_convert_dcsx_dcsy<T,I>>();
    #endif
    eslog::error("wrapper for convert_dcsx_dcsy not available\n");
}



template<typename T, typename I>
void convert_dcsx_dcsy<T,I>::set_matrix_src(MatrixCsxView_new<T,I> * M_src_)
{
    if(M_src != nullptr) eslog::error("source matrix is already set\n");
    if(M_src_ == nullptr) eslog::error("source matrix cannot be nullptr\n");

    M_src = M_src_;
}



template<typename T, typename I>
void convert_dcsx_dcsy<T,I>::set_matrix_dst(MatrixCsxView_new<T,I> * M_dst_)
{
    if(M_dst != nullptr) eslog::error("destination matrix is already set\n");
    if(M_dst_ == nullptr) eslog::error("destination matrix cannot be nullptr\n");

    M_dst = M_dst_;
}



template<typename T, typename I>
void convert_dcsx_dcsy<T,I>::preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    stacktimer::push("convert_dcsx_dcsy::preprocess_submit");

    if(called_preprocess) eslog::error("preprocess has already been called\n");
    if(M_src == nullptr) eslog::error("source matrix is not set\n");
    if(!M_src->ator->is_data_accessible_gpu()) eslog::error("source matrix must be gpu-accessible\n");

    this->internal_preprocess_submit(q, ator_persistent, ator_tmp_preprocess);

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T, typename I>
size_t convert_dcsx_dcsy<T,I>::get_wss_tmp_perform()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return wss_tmp_perform;
}



template<typename T, typename I>
void convert_dcsx_dcsy<T,I>::perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    stacktimer::push("convert_dcsx_dcsy::perform_submit");

    if(!called_preprocess) eslog::error("preprocess has not been called\n");
    if(ator_tmp_perform->get_capacity() < wss_tmp_perform) eslog::error("insufficient tmp allocator capacity\n");
    if(M_dst == nullptr) eslog::error("destination matrix is not set\n");
    if(!M_dst->ator->is_data_accessible_gpu()) eslog::error("destination matrix must be gpu-accessible\n");
    if(M_src->order == M_dst->order) eslog::error("source and destination orders must differ\n");
    if(M_src->nrows != M_dst->nrows || M_src->ncols != M_dst->ncols || M_src->nnz != M_dst->nnz) eslog::error("matrix sizes dont match\n");

    this->internal_perform_submit(q, ator_tmp_perform);

    stacktimer::pop();
}



#define INSTANTIATE_T_I(T,I) \
template class convert_dcsx_dcsy<T,I>;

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
