
#ifdef HAVE_ONEAPI

#include "wrappers/oneapi/operations/w_oneapi_scan_dvec_dvec.h"

#include "wrappers/oneapi/common_oneapi_mgm.h"

#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-local-typedef"
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
#include <oneapi/dpl/execution>
#pragma clang diagnostic pop
#include <oneapi/dpl/async>
namespace onedpl = oneapi::dpl;



namespace espreso {
namespace gpu {
namespace operations {



template<typename T>
void w_oneapi_scan_dvec_dvec<T>::internal_preprocess_submit(gpu::mgm::queue & /*q*/, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/)
{
    wss_tmp_perform = 0;
}



template<typename T>
void w_oneapi_scan_dvec_dvec<T>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * /*ator_tmp_perform*/)
{
    bool done = false;

    if(op == '+' && mode == 'E') {
        auto future_object = onedpl::experimental::exclusive_scan_async(onedpl::execution::make_device_policy(q->q), src->vals, src->vals + src->size, dst->vals, T{0}, std::plus<T>());
        future_object.wait();
        done = true;
    }
    if(op == '+' && mode == 'I') {
        auto future_object = onedpl::experimental::inclusive_scan_async(onedpl::execution::make_device_policy(q->q), src->vals, src->vals + src->size, dst->vals, T{0}, std::plus<T>());
        future_object.wait();
        done = true;
    }

    if(!done) {
        eslog::error("unimplemented scan variant\n");
    }
}



#define INSTANTIATE_T(T) \
template class w_oneapi_scan_dvec_dvec<T>;

    #define INSTANTIATE \
    INSTANTIATE_T(int32_t)

        INSTANTIATE

    #undef INSTANTIATE
#undef INSTANTIATE_T




}
}
}



#endif
