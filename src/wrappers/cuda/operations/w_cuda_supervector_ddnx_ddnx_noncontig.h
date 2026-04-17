
#ifndef SRC_WRAPPERS_CUDA_OPERATIONS_W_CUDA_SUPERVECTOR_DDNX_DDNX_NONCONTIG_H
#define SRC_WRAPPERS_CUDA_OPERATIONS_W_CUDA_SUPERVECTOR_DDNX_DDNX_NONCONTIG_H

#include "gpu/operations/supervector_ddnx_ddnx_noncontig.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_CUDA



template<typename T, typename I>
class w_cuda_supervector_ddnx_ddnx_noncontig : public supervector_ddnx_ddnx_noncontig<T,I>
{
public:
    w_cuda_supervector_ddnx_ddnx_noncontig() = default;
    virtual ~w_cuda_supervector_ddnx_ddnx_noncontig() = default;
protected:
    using mode = typename supervector_ddnx_ddnx_noncontig<T,I>::mode;
    using supervector_ddnx_ddnx_noncontig<T,I>::d_vec_src;
    using supervector_ddnx_ddnx_noncontig<T,I>::d_vec_dst;
    using supervector_ddnx_ddnx_noncontig<T,I>::d_map;
    using supervector_ddnx_ddnx_noncontig<T,I>::mode_val;
protected:
    void internal_perform_submit(gpu::mgm::queue & q) override;
};



#else



template<typename T, typename I>
class w_cuda_supervector_ddnx_ddnx_noncontig : public supervector_ddnx_ddnx_noncontig<T,I>
{
public:
    w_cuda_supervector_ddnx_ddnx_noncontig() { eslog::error("cuda wrapper is not available\n"); }
    virtual ~w_cuda_supervector_ddnx_ddnx_noncontig() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_CUDA_OPERATIONS_W_CUDA_SUPERVECTOR_DDNX_DDNX_NONCONTIG_H */
