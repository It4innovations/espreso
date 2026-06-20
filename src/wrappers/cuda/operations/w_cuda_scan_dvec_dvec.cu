
#ifdef HAVE_CUDA

#include "wrappers/cuda/operations/w_cuda_scan_dvec_dvec.h"

#include "wrappers/cuda/common_cuda_mgm.h"

#include <cub/device/device_scan.cuh>



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
void w_cuda_scan_dvec_dvec<T>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/)
{
    wss_tmp_perform = 0;

    bool done = false;

    if(op == '+' && mode == 'E') {
        CHECK(cub::DeviceScan::ExclusiveSum(nullptr, wss_tmp_perform, (T*)nullptr, (T*)nullptr, dst->size, q->stream));
        done = true;
    }
    if(op == '+' && mode == 'I') {
        CHECK(cub::DeviceScan::InclusiveSum(nullptr, wss_tmp_perform, (T*)nullptr, (T*)nullptr, dst->size, q->stream));
        done = true;
    }

    if(!done) {
        eslog::error("unimplemented scan variant\n");
    }
}



template<typename T>
void w_cuda_scan_dvec_dvec<T>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    bool done = false;

    if(op == '+' && mode == 'E') {
        CHECK(cub::DeviceScan::ExclusiveSum(ator_tmp_perform->get_pointer(), wss_tmp_perform, src->vals, dst->vals, dst->size, q->stream));
        done = true;
    }
    if(op == '+' && mode == 'I') {
        CHECK(cub::DeviceScan::InclusiveSum(ator_tmp_perform->get_pointer(), wss_tmp_perform, src->vals, dst->vals, dst->size, q->stream));
        done = true;
    }

    if(!done) {
        eslog::error("unimplemented scan variant\n");
    }
}



#define INSTANTIATE_T(T) \
template class w_cuda_scan_dvec_dvec<T>;

    #define INSTANTIATE \
    INSTANTIATE_T(int32_t)

        INSTANTIATE

    #undef INSTANTIATE
#undef INSTANTIATE_T




}
}
}



#endif
