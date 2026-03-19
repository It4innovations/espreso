
#ifndef SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEBLAS_GEMM_DDNX_DDNY_DDNZ_H
#define SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEBLAS_GEMM_DDNX_DDNY_DDNZ_H

#include "gpu/operations/gemm_ddnx_ddny_ddnz.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ONEAPI



template<typename T>
class w_oneblas_gemm_ddnx_ddny_ddnz : public gemm_ddnx_ddny_ddnz<T>
{
public:
    w_oneblas_gemm_ddnx_ddny_ddnz();
    virtual ~w_oneblas_gemm_ddnx_ddny_ddnz();
protected:
    using gemm_ddnx_ddny_ddnz<T>::handle_dnblas;
    using gemm_ddnx_ddny_ddnz<T>::A;
    using gemm_ddnx_ddny_ddnz<T>::B;
    using gemm_ddnx_ddny_ddnz<T>::C;
    using gemm_ddnx_ddny_ddnz<T>::wss_tmp_perform;
    using gemm_ddnx_ddny_ddnz<T>::alpha;
    using gemm_ddnx_ddny_ddnz<T>::beta;
protected:
    void internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) override;
    void internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform) override;
};



#else



template<typename T>
class w_oneblas_gemm_ddnx_ddny_ddnz : public gemm_ddnx_ddny_ddnz<T>
{
public:
    w_oneblas_gemm_ddnx_ddny_ddnz() { eslog::error("oneapi wrapper is not available\n"); }
    virtual ~w_oneblas_gemm_ddnx_ddny_ddnz() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEBLAS_GEMM_DDNX_DDNY_DDNZ_H */
