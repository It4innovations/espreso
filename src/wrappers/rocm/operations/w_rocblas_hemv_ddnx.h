
#ifndef SRC_WRAPPERS_ROCM_OPERATIONS_W_ROCBLAS_HEMV_DDNX_H
#define SRC_WRAPPERS_ROCM_OPERATIONS_W_ROCBLAS_HEMV_DDNX_H

#include "gpu/operations/hemv_ddnx.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ROCM



template<typename T>
class w_rocblas_hemv_ddnx : public hemv_ddnx<T>
{
public:
    w_rocblas_hemv_ddnx();
    virtual ~w_rocblas_hemv_ddnx();
protected:
    using hemv_ddnx<T>::handle_dnblas;
    using hemv_ddnx<T>::A;
    using hemv_ddnx<T>::x;
    using hemv_ddnx<T>::y;
    using hemv_ddnx<T>::wss_tmp_perform;
    using hemv_ddnx<T>::alpha;
    using hemv_ddnx<T>::beta;
protected:
    void internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) override;
    void internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform) override;
private:
    void do_call(gpu::mgm::queue & q, char stage);
};



#else



template<typename T>
class w_rocblas_hemv_ddnx : public hemv_ddnx<T>
{
public:
    w_rocblas_hemv_ddnx() { eslog::error("rocm wrapper is not available\n"); }
    virtual ~w_rocblas_hemv_ddnx() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ROCM_OPERATIONS_W_ROCBLAS_HEMV_DDNX_H */
