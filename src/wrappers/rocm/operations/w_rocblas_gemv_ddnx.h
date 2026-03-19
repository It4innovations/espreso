
#ifndef SRC_WRAPPERS_ROCM_OPERATIONS_W_ROCBLAS_GEMV_DDNX_H
#define SRC_WRAPPERS_ROCM_OPERATIONS_W_ROCBLAS_GEMV_DDNX_H

#include "gpu/operations/gemv_ddnx.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ROCM



template<typename T>
class w_rocblas_gemv_ddnx : public gemv_ddnx<T>
{
public:
    w_rocblas_gemv_ddnx();
    virtual ~w_rocblas_gemv_ddnx();
protected:
    using gemv_ddnx<T>::handle_dnblas;
    using gemv_ddnx<T>::A;
    using gemv_ddnx<T>::x;
    using gemv_ddnx<T>::y;
    using gemv_ddnx<T>::wss_tmp_perform;
    using gemv_ddnx<T>::alpha;
    using gemv_ddnx<T>::beta;
protected:
    void internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) override;
    void internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform) override;
private:
    void do_call(gpu::mgm::queue & q, char stage);
};



#else



template<typename T>
class w_rocblas_gemv_ddnx : public gemv_ddnx<T>
{
public:
    w_rocblas_gemv_ddnx() { eslog::error("rocm wrapper is not available\n"); }
    virtual ~w_rocblas_gemv_ddnx() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ROCM_OPERATIONS_W_ROCBLAS_GEMV_DDNX_H */
