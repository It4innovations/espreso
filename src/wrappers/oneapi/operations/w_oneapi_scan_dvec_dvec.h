
#ifndef SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SCAN_DVEC_DVEC_H
#define SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SCAN_DVEC_DVEC_H

#include "gpu/operations/scan_dvec_dvec.h"

#include <vector>



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ONEAPI



template<typename T>
class w_oneapi_scan_dvec_dvec : public scan_dvec_dvec<T>
{
public:
    w_oneapi_scan_dvec_dvec();
    virtual ~w_oneapi_scan_dvec_dvec();
protected:
    using scan_dvec_dvec<T>::src;
    using scan_dvec_dvec<T>::dst;
    using scan_dvec_dvec<T>::op;
    using scan_dvec_dvec<T>::mode;
    using scan_dvec_dvec<T>::called_preprocess;
    using scan_dvec_dvec<T>::wss_tmp_perform;
protected:
    void internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) override;
    void internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform) override;
private:
    std::vector<VectorDenseData_new<T>> group_sumss;
};



#else



template<typename T>
class w_oneapi_scan_dvec_dvec : public scan_dvec_dvec<T>
{
public:
    w_oneapi_scan_dvec_dvec() { eslog::error("oneapi wrapper is not available\n"); }
    virtual ~w_oneapi_scan_dvec_dvec() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SCAN_DVEC_DVEC_H */
