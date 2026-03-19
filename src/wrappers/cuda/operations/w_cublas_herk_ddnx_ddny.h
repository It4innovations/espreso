
#ifndef SRC_WRAPPERS_CUDA_OPERATIONS_W_CUBLAS_HERK_DDNX_DDNY_H
#define SRC_WRAPPERS_CUDA_OPERATIONS_W_CUBLAS_HERK_DDNX_DDNY_H

#include "gpu/operations/herk_ddnx_ddny.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_CUDA



template<typename T>
class w_cublas_herk_ddnx_ddny : public herk_ddnx_ddny<T>
{
public:
    w_cublas_herk_ddnx_ddny();
    virtual ~w_cublas_herk_ddnx_ddny();
protected:
    using herk_ddnx_ddny<T>::handle_dnblas;
    using herk_ddnx_ddny<T>::A;
    using herk_ddnx_ddny<T>::C;
    using herk_ddnx_ddny<T>::alpha;
    using herk_ddnx_ddny<T>::beta;
    using herk_ddnx_ddny<T>::mode;
    using herk_ddnx_ddny<T>::wss_tmp_perform;
protected:
    void internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) override;
    void internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform) override;
};



#else



template<typename T>
class w_cublas_herk_ddnx_ddny : public herk_ddnx_ddny<T>
{
public:
    w_cublas_herk_ddnx_ddny() { eslog::error("cuda wrapper is not available\n"); }
    virtual ~w_cublas_herk_ddnx_ddny() = default;
};



#endif



}
}
}



#endif /* SRC_WRAPPERS_CUDA_OPERATIONS_W_CUBLAS_HERK_DDNX_DDNY_H */
