
#ifndef SRC_GPU_OPERATIONS_SUBMATRIX_DCSX_DCSY_PRUNE_H
#define SRC_GPU_OPERATIONS_SUBMATRIX_DCSX_DCSY_PRUNE_H

#include "math/primitives_new.h"
#include "math/primitives_new/allocator_new.h"
#include "gpu/gpu_management.h"
#include "gpu/operations/submatrix_dcsx_dcsx_prune.h"
#include "gpu/operations/convert_dcsx_dcsy.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
class submatrix_dcsx_dcsy_prune
{
public:
    submatrix_dcsx_dcsy_prune() = default;
    submatrix_dcsx_dcsy_prune(const submatrix_dcsx_dcsy_prune &) = delete;
    submatrix_dcsx_dcsy_prune(submatrix_dcsx_dcsy_prune &&) = delete;
    submatrix_dcsx_dcsy_prune & operator=(const submatrix_dcsx_dcsy_prune &) = delete;
    submatrix_dcsx_dcsy_prune & operator=(submatrix_dcsx_dcsy_prune &&) = delete;
    virtual ~submatrix_dcsx_dcsy_prune() = default;
public:
    void set_bounds(size_t row_start_, size_t row_end_, size_t col_start_, size_t col_end_);
    void set_matrix_src(MatrixCsxView_new<T,I> * M_src_);
    void set_pruning(bool prune_rows_, bool prune_cols_);
    void set_matrix_dst_order(char dst_order_);
    void preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_dst_nrows();
    size_t get_dst_ncols();
    size_t get_dst_nnz();
    size_t get_wss_tmp_perform();
    VectorDenseView_new<I> get_nonempty_rows();
    VectorDenseView_new<I> get_nonempty_cols();
    void set_matrix_dst(MatrixCsxView_new<T,I> * M_dst_);
    void perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform);
private:
    size_t row_start = 0;
    size_t row_end = 0;
    size_t col_start = 0;
    size_t col_end = 0;
    MatrixCsxView_new<T,I> * M_src = nullptr;
    MatrixCsxView_new<T,I> * M_dst = nullptr;
    size_t wss_tmp_perform = 0;
    char dst_order = '_';
    bool prune_rows = false;
    bool prune_cols = false;
    bool called_set_bounds = false;
    bool called_set_pruning = false;
    bool called_preprocess = false;
    bool called_perform = false;
private:
    AllocatorWrapper_new ator_tmp_linear;
    size_t wss_tmp_perform_linear = 0;
    size_t wss_tmp_perform_overlap = 0;
    std::unique_ptr<submatrix_dcsx_dcsx_prune<T,I>> op_sub_prune;
    std::unique_ptr<convert_dcsx_dcsy<T,I>> op_convert;
    MatrixCsxData_new<T,I> M_sub_pruned;
    AllocatorWrapper_new ator_tmp_wrapper;
};



}
}
}

#endif /* SRC_GPU_OPERATIONS_SUBMATRIX_DCSX_DCSY_PRUNE_H */
