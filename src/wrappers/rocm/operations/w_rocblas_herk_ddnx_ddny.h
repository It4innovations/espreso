
#ifndef SRC_WRAPPERS_ROCM_OPERATIONS_W_ROCBLAS_HERK_DDNX_DDNY_H
#define SRC_WRAPPERS_ROCM_OPERATIONS_W_ROCBLAS_HERK_DDNX_DDNY_H

#include "gpu/operations/herk_ddnx_ddny.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ROCM



template<typename T>
struct w_rocblas_herk_ddnx_ddny_data;

template<typename T>
class w_rocblas_herk_ddnx_ddny : public herk_ddnx_ddny<T>
{
public:
    w_rocblas_herk_ddnx_ddny();
    virtual ~w_rocblas_herk_ddnx_ddny();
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
private:
    void do_call(gpu::mgm::queue & q, char stage);
private:
    std::unique_ptr<w_rocblas_herk_ddnx_ddny_data<T>> data;
};



#else



template<typename T>
class w_rocblas_herk_ddnx_ddny : public herk_ddnx_ddny<T>
{
public:
    w_rocblas_herk_ddnx_ddny() { eslog::error("rocm wrapper is not available\n"); }
    virtual ~w_rocblas_herk_ddnx_ddny() = default;
};



#endif



}
}
}



#endif /* SRC_WRAPPERS_ROCM_OPERATIONS_W_ROCBLAS_HERK_DDNX_DDNY_H */
