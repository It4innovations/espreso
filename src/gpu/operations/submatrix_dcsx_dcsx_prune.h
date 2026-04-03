
#ifndef SRC_GPU_OPERATIONS_SUBMATRIX_DCSX_DCSX_PRUNE_H
#define SRC_GPU_OPERATIONS_SUBMATRIX_DCSX_DCSX_PRUNE_H

#include "math/primitives_new.h"
#include "math/primitives_new/allocator_new.h"
#include "gpu/gpu_management.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
class submatrix_dcsx_dcsx_prune
{
protected:
    submatrix_dcsx_dcsx_prune() = default;
public:
    submatrix_dcsx_dcsx_prune(const submatrix_dcsx_dcsx_prune &) = delete;
    submatrix_dcsx_dcsx_prune(submatrix_dcsx_dcsx_prune &&) = delete;
    submatrix_dcsx_dcsx_prune & operator=(const submatrix_dcsx_dcsx_prune &) = delete;
    submatrix_dcsx_dcsx_prune & operator=(submatrix_dcsx_dcsx_prune &&) = delete;
    virtual ~submatrix_dcsx_dcsx_prune() = default;
public:
    static std::unique_ptr<submatrix_dcsx_dcsx_prune<T,I>> make();
public:
    void set_bounds(size_t row_start_, size_t row_end_, size_t col_start_, size_t col_end_);
    void set_matrix_src(MatrixCsxView_new<T,I> * M_src_);
    void set_pruning(bool prune_rows_, bool prune_cols_);
    void preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_dst_nrows();
    size_t get_dst_ncols();
    size_t get_dst_nnz();
    size_t get_wss_tmp_perform();
    VectorDenseView_new<I> get_nonempty_rows();
    VectorDenseView_new<I> get_nonempty_cols();
    void set_matrix_dst(MatrixCsxView_new<T,I> * M_dst_);
    void perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform);
protected:
    MatrixCsxView_new<T,I> * M_src = nullptr;
    MatrixCsxView_new<T,I> * M_dst = nullptr;
    size_t row_start = 0;
    size_t row_end = 0;
    size_t col_start = 0;
    size_t col_end = 0;
    bool prune_rows = false;
    bool prune_cols = false;
    VectorDenseData_new<I> map_ipd_ipi;
    VectorDenseData_new<I> map_isd_isi;
protected:
    bool called_set_bounds = false;
    bool called_set_pruning = false;
    bool called_preprocess = false;
protected:
    bool prune_primary = false;
    bool prune_secdary = false;
    size_t primary_start = 0;
    size_t primary_end = 0;
    size_t secdary_start = 0;
    size_t secdary_end = 0;
    size_t prn_size_primary = 0;
    size_t prn_size_secdary = 0;
    size_t dst_nnz = 0;
    size_t wss_tmp_perform = 0;
protected:
    virtual void internal_preprocess_submit(gpu::mgm::queue & /*q*/, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) { eslog::error("missing override method in derived type\n"); }
    virtual void internal_perform_submit(gpu::mgm::queue & /*q*/, AllocatorSinglePointer_new * /*ator_tmp_perform*/) { eslog::error("missing override method in derived type\n"); }
};



}
}
}

#endif /* SRC_GPU_OPERATIONS_SUBMATRIX_DCSX_DCSX_PRUNE_H */
