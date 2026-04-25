
#ifndef SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_LINCOMB_DDNX_DDNX_DDNX_H
#define SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_LINCOMB_DDNX_DDNX_DDNX_H

#include "gpu/operations/lincomb_ddnx_ddnx_ddnx.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ONEAPI



template<typename T>
class w_oneapi_lincomb_ddnx_ddnx_ddnx : public lincomb_ddnx_ddnx_ddnx<T>
{
public:
    w_oneapi_lincomb_ddnx_ddnx_ddnx() = default;
    virtual ~w_oneapi_lincomb_ddnx_ddnx_ddnx() = default;
protected:
    using lincomb_ddnx_ddnx_ddnx<T>::X;
    using lincomb_ddnx_ddnx_ddnx<T>::A;
    using lincomb_ddnx_ddnx_ddnx<T>::B;
    using lincomb_ddnx_ddnx_ddnx<T>::alpha;
    using lincomb_ddnx_ddnx_ddnx<T>::beta;
protected:
    void internal_perform_submit(gpu::mgm::queue & q) override;
};



#else



template<typename T>
class w_oneapi_lincomb_ddnx_ddnx_ddnx : public lincomb_ddnx_ddnx_ddnx<T>
{
public:
    w_oneapi_lincomb_ddnx_ddnx_ddnx() { eslog::error("oneapi wrapper is not available\n"); }
    virtual ~w_oneapi_lincomb_ddnx_ddnx_ddnx() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_LINCOMB_DDNX_DDNX_DDNX_H */
