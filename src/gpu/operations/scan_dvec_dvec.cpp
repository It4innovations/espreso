
#include "gpu/operations/scan_dvec_dvec.h"

#include "basis/utilities/stacktimer.h"
#include "wrappers/cuda/operations/w_cuda_scan_dvec_dvec.h"
#include "wrappers/rocm/operations/w_rocm_scan_dvec_dvec.h"
#include "wrappers/oneapi/operations/w_oneapi_scan_dvec_dvec.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
std::unique_ptr<scan_dvec_dvec<T>> scan_dvec_dvec<T>::make()
{
    #ifdef ESPRESO_USE_WRAPPER_GPU_CUDA
        return std::make_unique<w_cuda_scan_dvec_dvec<T>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ROCM
        return std::make_unique<w_rocm_scan_dvec_dvec<T>>();
    #endif
    #ifdef ESPRESO_USE_WRAPPER_GPU_ONEAPI
        return std::make_unique<w_oneapi_scan_dvec_dvec<T>>();
    #endif
    eslog::error("wrapper for scan_dvec_dvec not available\n");
}



template<typename T>
void scan_dvec_dvec<T>::set_vector_src(VectorDenseView_new<T> * src_)
{
    if(src != nullptr) eslog::error("src vector is already set\n");

    src = src_;
}



template<typename T>
void scan_dvec_dvec<T>::set_vector_dst(VectorDenseView_new<T> * dst_)
{
    if(dst != nullptr) eslog::error("dst vector is already set\n");

    dst = dst_;
}



template<typename T>
void scan_dvec_dvec<T>::set_operation(char op_)
{
    if(op != '_') eslog::error("operation is already set\n");

    op = op_;
}



template<typename T>
void scan_dvec_dvec<T>::set_mode(char mode_)
{
    if(mode != '_') eslog::error("mode is already set\n");

    mode = mode_;
}




template<typename T>
void scan_dvec_dvec<T>::preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    stacktimer::push("scan_dvec_dvec::preprocess_submit");

    if(src == nullptr) eslog::error("src vector is not set\n");
    if(dst == nullptr) eslog::error("dst vector is not set\n");
    if(op == '_') eslog::error("operation is not set\n");
    if(op != '+') eslog::error("wrong operation\n"); // todo more operations as needed
    if(mode == '_') eslog::error("mode is not set\n");
    if(mode != 'I' && mode != 'E') eslog::error("wrong mode\n");
    if(src->size != dst->size) eslog::error("vectors have different sizes\n");

    this->internal_preprocess_submit(q, ator_persistent, ator_tmp_preprocess);

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T>
size_t scan_dvec_dvec<T>::get_wss_tmp_perform()
{
    if(!called_preprocess) eslog::error("preprocess has not been called\n");

    return wss_tmp_perform;
}



template<typename T>
void scan_dvec_dvec<T>::perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    stacktimer::push("scan_dvec_dvec::perform_submit");

    if(!called_preprocess) eslog::error("preprocess has not been called\n");
    if(wss_tmp_perform > 0 && ator_tmp_perform == nullptr) eslog::error("allocator cannot be nullptr\n");
    if(ator_tmp_perform->get_capacity() < wss_tmp_perform) eslog::error("insufficient tmp allocator capacity\n");

    this->internal_perform_submit(q, ator_tmp_perform);

    stacktimer::pop();
}



template<typename T>
void scan_dvec_dvec<T>::submit_all(gpu::mgm::queue q, VectorDenseView_new<T> * src, VectorDenseView_new<T> * dst, char op, char mode, Allocator_new * ator_tmp)
{
    std::unique_ptr<scan_dvec_dvec<T>> instance = scan_dvec_dvec<T>::make();
    instance->set_vector_src(src);
    instance->set_vector_dst(dst);
    instance->set_operation(op);
    instance->set_mode(mode);
    instance->preprocess_submit(q, ator_tmp, ator_tmp);
    AllocatorSinglePointer_new::alloc_from_with_scope(ator_tmp, instance->get_wss_tmp_perform(), [&](AllocatorSinglePointer_new & ator){
        instance->perform_submit(q, &ator);
    });
}



#define INSTANTIATE_T(T) \
template class scan_dvec_dvec<T>;

    #define INSTANTIATE \
    INSTANTIATE_T(int32_t)

        INSTANTIATE

    #undef INSTANTIATE
#undef INSTANTIATE_T



}
}
}
