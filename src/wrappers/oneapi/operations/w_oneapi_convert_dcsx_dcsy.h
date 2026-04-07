
#ifndef SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_CONVERT_DCSX_DCSY_H
#define SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_CONVERT_DCSX_DCSY_H

#include "gpu/operations/convert_dcsx_dcsy.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ONEAPI



template<typename I>
struct w_oneapi_convert_dcsx_dcsy_data;

template<typename T, typename I>
class w_oneapi_convert_dcsx_dcsy : public convert_dcsx_dcsy<T,I>
{
public:
    w_oneapi_convert_dcsx_dcsy();
    virtual ~w_oneapi_convert_dcsx_dcsy();
protected:
    using convert_dcsx_dcsy<T,I>::M_src;
    using convert_dcsx_dcsy<T,I>::M_dst;
    using convert_dcsx_dcsy<T,I>::wss_tmp_perform;
protected:
    void internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) override;
    void internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform) override;
private:
    std::unique_ptr<w_oneapi_convert_dcsx_dcsy_data<I>> data;
};



#else



template<typename T, typename I>
class w_oneapi_convert_dcsx_dcsy : public convert_dcsx_dcsy<T,I>
{
public:
    w_oneapi_convert_dcsx_dcsy() { eslog::error("oneapi wrapper is not available\n"); }
    virtual ~w_oneapi_convert_dcsx_dcsy() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_CONVERT_DCSX_DCSY_H */
