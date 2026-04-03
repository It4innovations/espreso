
#ifndef SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SUBMATRIX_DCSX_DCSX_H
#define SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SUBMATRIX_DCSX_DCSX_H

#include "gpu/operations/submatrix_dcsx_dcsx.h"



namespace espreso {
namespace gpu {
namespace operations {



#ifdef HAVE_ONEAPI



template<typename T, typename I>
class w_oneapi_submatrix_dcsx_dcsx : public submatrix_dcsx_dcsx<T,I>
{
public:
    w_oneapi_submatrix_dcsx_dcsx() = default;
    virtual ~w_oneapi_submatrix_dcsx_dcsx() = default;
protected:
    using submatrix_dcsx_dcsx<T,I>::primary_start;
    using submatrix_dcsx_dcsx<T,I>::primary_end;
    using submatrix_dcsx_dcsx<T,I>::secdary_start;
    using submatrix_dcsx_dcsx<T,I>::secdary_end;
    using submatrix_dcsx_dcsx<T,I>::M_src;
    using submatrix_dcsx_dcsx<T,I>::M_dst;
    using submatrix_dcsx_dcsx<T,I>::wss_tmp_perform;
    using submatrix_dcsx_dcsx<T,I>::dst_nnz;
protected:
    void internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) override;
    void internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform) override;
private:
    VectorDenseData_new<I> src_start_ptrs;
    VectorDenseData_new<I> src_end_ptrs;
    VectorDenseData_new<I> dst_ptrs;
};



#else



template<typename T, typename I>
class w_oneapi_submatrix_dcsx_dcsx : public submatrix_dcsx_dcsx<T,I>
{
public:
    w_oneapi_submatrix_dcsx_dcsx() { eslog::error("oneapi wrapper is not available\n"); }
    virtual ~w_oneapi_submatrix_dcsx_dcsx() = default;
};



#endif



}
}
}

#endif /* SRC_WRAPPERS_ONEAPI_OPERATIONS_W_ONEAPI_SUBMATRIX_DCSX_DCSX_H */
