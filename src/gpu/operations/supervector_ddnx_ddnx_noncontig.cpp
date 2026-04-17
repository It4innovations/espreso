
#include "gpu/operations/supervector_ddnx_ddnx_noncontig.h"

#include "basis/utilities/stacktimer.h"
#include "wrappers/cuda/operations/w_cuda_supervector_ddnx_ddnx_noncontig.h"
#include "wrappers/rocm/operations/w_rocm_supervector_ddnx_ddnx_noncontig.h"
#include "wrappers/oneapi/operations/w_oneapi_supervector_ddnx_ddnx_noncontig.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
std::unique_ptr<supervector_ddnx_ddnx_noncontig<T,I>> supervector_ddnx_ddnx_noncontig<T,I>::make()
{
    #ifdef ESPRESO_USE_WRAPPER_GPU_CUDA
        return std::make_unique<w_cuda_supervector_ddnx_ddnx_noncontig<T,I>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ROCM
        return std::make_unique<w_rocm_supervector_ddnx_ddnx_noncontig<T,I>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ONEAPI
        return std::make_unique<w_oneapi_supervector_ddnx_ddnx_noncontig<T,I>>();
    #endif
    eslog::error("wrapper for supervector_ddnx_ddnx_noncontig not available\n");
}



template<typename T, typename I>
void supervector_ddnx_ddnx_noncontig<T,I>::set_vector_src(VectorDenseView_new<T> * d_vec_src_)
{
    if(d_vec_src != nullptr) eslog::error("source vector is already set\n");
    if(d_vec_src_ == nullptr) eslog::error("source vector cannot be nullptr\n");

    d_vec_src = d_vec_src_;
}



template<typename T, typename I>
void supervector_ddnx_ddnx_noncontig<T,I>::set_vector_dst(VectorDenseView_new<T> * d_vec_dst_)
{
    if(d_vec_dst != nullptr) eslog::error("destination vector is already set\n");
    if(d_vec_dst_ == nullptr) eslog::error("destination vector cannot be nullptr\n");

    d_vec_dst = d_vec_dst_;
}



template<typename T, typename I>
void supervector_ddnx_ddnx_noncontig<T,I>::set_map(VectorDenseView_new<I> * d_map_)
{
    if(called_set_map) eslog::error("map is already set\n");

    d_map = d_map_;

    called_set_map = true;
}



template<typename T, typename I>
void supervector_ddnx_ddnx_noncontig<T,I>::set_mode(mode mode_val_)
{
    mode_val = mode_val_;
}



template<typename T, typename I>
void supervector_ddnx_ddnx_noncontig<T,I>::perform_submit(gpu::mgm::queue & q)
{
    stacktimer::push("supervector_ddnx_ddnx_noncontig::perform_submit");

    if(d_vec_src == nullptr) eslog::error("source matrix is not set\n");
    if(d_vec_dst == nullptr) eslog::error("destination matrix is not set\n");
    if(d_map != nullptr && d_map->size != d_vec_src->size) eslog::error("incompatible map size\n");

    this->internal_perform_submit(q);

    stacktimer::pop();
}



template<typename T, typename I>
void supervector_ddnx_ddnx_noncontig<T,I>::submit_all(gpu::mgm::queue q, VectorDenseView_new<T> * d_vec_src, VectorDenseView_new<T> * d_vec_dst, VectorDenseView_new<I> * d_map, mode mode_val)
{
    auto instance = supervector_ddnx_ddnx_noncontig<T,I>::make();
    instance->set_vector_src(d_vec_src);
    instance->set_vector_dst(d_vec_dst);
    instance->set_map(d_map);
    instance->set_mode(mode_val);
    instance->perform_submit(q);
}



#define INSTANTIATE_T_I(T,I) \
template class supervector_ddnx_ddnx_noncontig<T,I>;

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
