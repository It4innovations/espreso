
#ifndef SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEBLAS_TRSM_DDNX_DDNY_H
#define SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEBLAS_TRSM_DDNX_DDNY_H

#include "gpu/operations/trsm_ddnx_ddny.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ONEAPI



template<typename T>
class w_oneblas_trsm_ddnx_ddny : public trsm_ddnx_ddny<T>
{
public:
    w_oneblas_trsm_ddnx_ddny();
    virtual ~w_oneblas_trsm_ddnx_ddny();
protected:
    using trsm_ddnx_ddny<T>::handle_dnblas;
    using trsm_ddnx_ddny<T>::A;
    using trsm_ddnx_ddny<T>::X;
    using trsm_ddnx_ddny<T>::wss_tmp_perform;
protected:
    void internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) override;
    void internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform) override;
};



#else



template<typename T>
class w_oneblas_trsm_ddnx_ddny : public trsm_ddnx_ddny<T>
{
public:
    w_oneblas_trsm_ddnx_ddny() { eslog::error("oneapi wrapper is not available\n"); }
    virtual ~w_oneblas_trsm_ddnx_ddny() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEBLAS_TRSM_DDNX_DDNY_H */
