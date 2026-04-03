
#ifndef SRC_GPU_OPERATIONS_SUBMATRIX_DCSX_DCSY_H
#define SRC_GPU_OPERATIONS_SUBMATRIX_DCSX_DCSY_H

#include "math/primitives_new.h"
#include "math/primitives_new/allocator_new.h"
#include "gpu/gpu_management.h"
#include "gpu/operations/submatrix_dcsx_dcsx.h"
#include "gpu/operations/convert_dcsx_dcsy.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
class submatrix_dcsx_dcsy
{
public:
    submatrix_dcsx_dcsy() = default;
    submatrix_dcsx_dcsy(const submatrix_dcsx_dcsy &) = delete;
    submatrix_dcsx_dcsy(submatrix_dcsx_dcsy &&) = delete;
    submatrix_dcsx_dcsy & operator=(const submatrix_dcsx_dcsy &) = delete;
    submatrix_dcsx_dcsy & operator=(submatrix_dcsx_dcsy &&) = delete;
    virtual ~submatrix_dcsx_dcsy() = default;
public:
    void set_bounds(size_t row_start_, size_t row_end_, size_t col_start_, size_t col_end_);
    void set_matrix_src(MatrixCsxView_new<T,I> * M_src_);
    void set_matrix_dst_order(char dst_order_);
    void preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_dst_nnz();
    size_t get_wss_tmp_perform();
    void set_matrix_dst(MatrixCsxView_new<T,I> * M_dst_);
    void perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform);
private:
    size_t row_start = 0;
    size_t row_end = 0;
    size_t col_start = 0;
    size_t col_end = 0;
    MatrixCsxView_new<T,I> * M_src = nullptr;
    MatrixCsxView_new<T,I> * M_dst = nullptr;
    size_t dst_nnz = 0;
    size_t wss_tmp_perform = 0;
    char dst_order = '_';
    bool called_set_bounds = false;
    bool called_preprocess = false;
    bool called_perform = false;
private:
    AllocatorWrapper_new ator_tmp_linear;
    size_t wss_tmp_perform_linear = 0;
    size_t wss_tmp_perform_overlap = 0;
    std::unique_ptr<submatrix_dcsx_dcsx<T,I>> op_sub;
    std::unique_ptr<convert_dcsx_dcsy<T,I>> op_convert;
    MatrixCsxData_new<T,I> M_sub;
    AllocatorWrapper_new ator_tmp_wrapper;
private:
    virtual void internal_preprocess_submit(gpu::mgm::queue & /*q*/, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) { eslog::error("missing override method in derived type\n"); }
    virtual void internal_perform_submit(gpu::mgm::queue & /*q*/, AllocatorSinglePointer_new * /*ator_tmp_perform*/) { eslog::error("missing override method in derived type\n"); }
};



}
}
}

#endif /* SRC_GPU_OPERATIONS_SUBMATRIX_DCSX_DCSY_H */
