
#ifndef SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SUPERVECTOR_DDNX_DDNX_NONCONTIG_H
#define SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SUPERVECTOR_DDNX_DDNX_NONCONTIG_H

#include "gpu/operations/supervector_ddnx_ddnx_noncontig.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ONEAPI



template<typename T, typename I>
class w_oneapi_supervector_ddnx_ddnx_noncontig : public supervector_ddnx_ddnx_noncontig<T,I>
{
public:
    w_oneapi_supervector_ddnx_ddnx_noncontig() = default;
    virtual ~w_oneapi_supervector_ddnx_ddnx_noncontig() = default;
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
class w_oneapi_supervector_ddnx_ddnx_noncontig : public supervector_ddnx_ddnx_noncontig<T,I>
{
public:
    w_oneapi_supervector_ddnx_ddnx_noncontig() { eslog::error("oneapi wrapper is not available\n"); }
    virtual ~w_oneapi_supervector_ddnx_ddnx_noncontig() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SUPERVECTOR_DDNX_DDNX_NONCONTIG_H */
