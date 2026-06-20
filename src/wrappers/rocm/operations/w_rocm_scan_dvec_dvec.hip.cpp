
#ifdef HAVE_ROCM

#include "wrappers/rocm/operations/w_rocm_scan_dvec_dvec.h"

#include "wrappers/rocm/common_rocm_mgm.h"

#include <rocprim/rocprim.hpp>



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
void w_rocm_scan_dvec_dvec<T>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/)
{
    wss_tmp_perform = 0;

    bool done = false;

    if(op == '+' && mode == 'E') {
        CHECK(rocprim::exclusive_scan(nullptr, wss_tmp_perform, (T*)nullptr, (T*)nullptr, T{0}, dst->size, [] __device__ (T a, T b){return a+b;}, q->stream));
        done = true;
    }
    if(op == '+' && mode == 'I') {
        CHECK(rocprim::inclusive_scan(nullptr, wss_tmp_perform, (T*)nullptr, (T*)nullptr, T{0}, dst->size, [] __device__ (T a, T b){return a+b;}, q->stream));
        done = true;
    }

    if(!done) {
        eslog::error("unimplemented scan variant\n");
    }
}



template<typename T>
void w_rocm_scan_dvec_dvec<T>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    bool done = false;

    if(op == '+' && mode == 'E') {
        CHECK(rocprim::exclusive_scan(ator_tmp_perform->get_pointer(), wss_tmp_perform, src->vals, dst->vals, T{0}, dst->size, [] __device__ (T a, T b){return a+b;}, q->stream));
        done = true;
    }
    if(op == '+' && mode == 'I') {
        CHECK(rocprim::inclusive_scan(ator_tmp_perform->get_pointer(), wss_tmp_perform, src->vals, dst->vals, T{0}, dst->size, [] __device__ (T a, T b){return a+b;}, q->stream));
        done = true;
    }

    if(!done) {
        eslog::error("unimplemented scan variant\n");
    }
}



#define INSTANTIATE_T(T) \
template class w_rocm_scan_dvec_dvec<T>;

    #define INSTANTIATE \
    INSTANTIATE_T(int32_t)

        INSTANTIATE

    #undef INSTANTIATE
#undef INSTANTIATE_T




}
}
}



#endif
