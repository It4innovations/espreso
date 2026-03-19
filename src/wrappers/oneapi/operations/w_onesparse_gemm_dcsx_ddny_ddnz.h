
#ifndef SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONESPARSE_GEMM_DCSX_DDNY_DDNZ_H
#define SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONESPARSE_GEMM_DCSX_DDNY_DDNZ_H

#include "gpu/operations/gemm_dcsx_ddny_ddnz.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ONEAPI



template<typename T, typename I>
class w_onesparse_gemm_dcsx_ddny_ddnz : public gemm_dcsx_ddny_ddnz<T,I>
{
public:
    w_onesparse_gemm_dcsx_ddny_ddnz();
    virtual ~w_onesparse_gemm_dcsx_ddny_ddnz();
protected:
    using gemm_dcsx_ddny_ddnz<T,I>::handle_spblas;
    using gemm_dcsx_ddny_ddnz<T,I>::A;
    using gemm_dcsx_ddny_ddnz<T,I>::B;
    using gemm_dcsx_ddny_ddnz<T,I>::C;
    using gemm_dcsx_ddny_ddnz<T,I>::wss_tmp_perform;
    using gemm_dcsx_ddny_ddnz<T,I>::alpha;
    using gemm_dcsx_ddny_ddnz<T,I>::beta;
protected:
    void internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) override;
    void internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform) override;
};



#else



template<typename T, typename I>
class w_onesparse_gemm_dcsx_ddny_ddnz : public gemm_dcsx_ddny_ddnz<T,I>
{
public:
    w_onesparse_gemm_dcsx_ddny_ddnz() { eslog::error("oneapi wrapper is not available\n"); }
    virtual ~w_onesparse_gemm_dcsx_ddny_ddnz() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONESPARSE_GEMM_DCSX_DDNY_DDNZ_H */
