
#ifndef SRC_WRAPPERS_ROCM_OPERATIONSW_ROCBLAS_COPY_DDNX_DDNX_H
#define SRC_WRAPPERS_ROCM_OPERATIONSW_ROCBLAS_COPY_DDNX_DDNX_H

#include "gpu/operations/convert_ddnx_ddny.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ROCM



template<typename T>
class w_rocblas_convert_ddnx_ddny : public convert_ddnx_ddny<T>
{
public:
    w_rocblas_convert_ddnx_ddny() = default;
    virtual ~w_rocblas_convert_ddnx_ddny() = default;
protected:
    using convert_ddnx_ddny<T>::handle_dnblas;
    using convert_ddnx_ddny<T>::M_src;
    using convert_ddnx_ddny<T>::M_dst;
    using convert_ddnx_ddny<T>::wss_tmp_perform;
protected:
    void internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) override;
    void internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform) override;
private:
    void do_call(gpu::mgm::queue & q, char stage);
};



#else



template<typename T>
class w_rocblas_convert_ddnx_ddny : public convert_ddnx_ddny<T>
{
public:
    w_rocblas_convert_ddnx_ddny() { eslog::error("rocm wrapper is not available\n"); }
    virtual ~w_rocblas_convert_ddnx_ddny() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ROCM_OPERATIONSW_ROCBLAS_COPY_DDNX_DDNX_H */
