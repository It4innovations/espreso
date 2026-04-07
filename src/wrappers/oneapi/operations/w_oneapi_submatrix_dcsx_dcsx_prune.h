
#ifndef SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SUBMATRIX_DCSX_DCSX_PRUNE_H
#define SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SUBMATRIX_DCSX_DCSX_PRUNE_H

#include "gpu/operations/submatrix_dcsx_dcsx_prune.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ONEAPI



template<typename T, typename I>
class w_oneapi_submatrix_dcsx_dcsx_prune : public submatrix_dcsx_dcsx_prune<T,I>
{
public:
    w_oneapi_submatrix_dcsx_dcsx_prune() = default;
    virtual ~w_oneapi_submatrix_dcsx_dcsx_prune() = default;
protected:
    using submatrix_dcsx_dcsx_prune<T,I>::primary_start;
    using submatrix_dcsx_dcsx_prune<T,I>::primary_end;
    using submatrix_dcsx_dcsx_prune<T,I>::secdary_start;
    using submatrix_dcsx_dcsx_prune<T,I>::secdary_end;
    using submatrix_dcsx_dcsx_prune<T,I>::M_src;
    using submatrix_dcsx_dcsx_prune<T,I>::M_dst;
    using submatrix_dcsx_dcsx_prune<T,I>::prn_size_primary;
    using submatrix_dcsx_dcsx_prune<T,I>::prn_size_secdary;
    using submatrix_dcsx_dcsx_prune<T,I>::dst_nnz;
    using submatrix_dcsx_dcsx_prune<T,I>::wss_tmp_perform;
    using submatrix_dcsx_dcsx_prune<T,I>::prune_primary;
    using submatrix_dcsx_dcsx_prune<T,I>::prune_secdary;
    using submatrix_dcsx_dcsx_prune<T,I>::map_ipd_ipi;
    using submatrix_dcsx_dcsx_prune<T,I>::map_isd_isi;
protected:
    void internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) override;
    void internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform) override;
private:
    VectorDenseData_new<I> map_ipd_start;
    VectorDenseData_new<I> map_ipd_end;
    VectorDenseData_new<I> map_isi_isd;
    VectorDenseData_new<I> dst_ptrs;
};



#else



template<typename T, typename I>
class w_oneapi_submatrix_dcsx_dcsx_prune : public submatrix_dcsx_dcsx_prune<T,I>
{
public:
    w_oneapi_submatrix_dcsx_dcsx_prune() { eslog::error("oneapi wrapper is not available\n"); }
    virtual ~w_oneapi_submatrix_dcsx_dcsx_prune() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SUBMATRIX_DCSX_DCSX_PRUNE_H */
