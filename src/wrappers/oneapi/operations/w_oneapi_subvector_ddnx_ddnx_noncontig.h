
#ifndef SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SUBVECTOR_DDNX_DDNX_NONCONTIG_H
#define SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SUBVECTOR_DDNX_DDNX_NONCONTIG_H

#include "gpu/operations/subvector_ddnx_ddnx_noncontig.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ONEAPI



template<typename T, typename I>
class w_oneapi_subvector_ddnx_ddnx_noncontig : public subvector_ddnx_ddnx_noncontig<T,I>
{
public:
    w_oneapi_subvector_ddnx_ddnx_noncontig() = default;
    virtual ~w_oneapi_subvector_ddnx_ddnx_noncontig() = default;
protected:
    using subvector_ddnx_ddnx_noncontig<T,I>::d_vec_src;
    using subvector_ddnx_ddnx_noncontig<T,I>::d_vec_dst;
    using subvector_ddnx_ddnx_noncontig<T,I>::d_map;
protected:
    void internal_perform_submit(gpu::mgm::queue & q) override;
};



#else



template<typename T, typename I>
class w_oneapi_subvector_ddnx_ddnx_noncontig : public subvector_ddnx_ddnx_noncontig<T,I>
{
public:
    w_oneapi_subvector_ddnx_ddnx_noncontig() { eslog::error("oneapi wrapper is not available\n"); }
    virtual ~w_oneapi_subvector_ddnx_ddnx_noncontig() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SUBVECTOR_DDNX_DDNX_NONCONTIG_H */
