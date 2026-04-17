
#ifndef SRC_WRAPPERS_CUDA_OPERATIONS_W_CUDA_SUBVECTOR_DDNX_DDNX_NONCONTIG_H
#define SRC_WRAPPERS_CUDA_OPERATIONS_W_CUDA_SUBVECTOR_DDNX_DDNX_NONCONTIG_H

#include "gpu/operations/subvector_ddnx_ddnx_noncontig.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_CUDA



template<typename T, typename I>
class w_cuda_subvector_ddnx_ddnx_noncontig : public subvector_ddnx_ddnx_noncontig<T,I>
{
public:
    w_cuda_subvector_ddnx_ddnx_noncontig() = default;
    virtual ~w_cuda_subvector_ddnx_ddnx_noncontig() = default;
protected:
    using subvector_ddnx_ddnx_noncontig<T,I>::d_vec_src;
    using subvector_ddnx_ddnx_noncontig<T,I>::d_vec_dst;
    using subvector_ddnx_ddnx_noncontig<T,I>::d_map;
protected:
    void internal_perform_submit(gpu::mgm::queue & q) override;
};



#else



template<typename T, typename I>
class w_cuda_subvector_ddnx_ddnx_noncontig : public subvector_ddnx_ddnx_noncontig<T,I>
{
public:
    w_cuda_subvector_ddnx_ddnx_noncontig() { eslog::error("cuda wrapper is not available\n"); }
    virtual ~w_cuda_subvector_ddnx_ddnx_noncontig() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_CUDA_OPERATIONS_W_CUDA_SUBVECTOR_DDNX_DDNX_NONCONTIG_H */
