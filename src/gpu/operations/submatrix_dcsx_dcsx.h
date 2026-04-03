
#ifndef SRC_GPU_OPERATIONS_SUBMATRIX_DCSX_DCSX_H
#define SRC_GPU_OPERATIONS_SUBMATRIX_DCSX_DCSX_H

#include "math/primitives_new.h"
#include "math/primitives_new/allocator_new.h"
#include "gpu/gpu_management.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
class submatrix_dcsx_dcsx
{
protected:
    submatrix_dcsx_dcsx() = default;
public:
    submatrix_dcsx_dcsx(const submatrix_dcsx_dcsx &) = delete;
    submatrix_dcsx_dcsx(submatrix_dcsx_dcsx &&) = delete;
    submatrix_dcsx_dcsx & operator=(const submatrix_dcsx_dcsx &) = delete;
    submatrix_dcsx_dcsx & operator=(submatrix_dcsx_dcsx &&) = delete;
    virtual ~submatrix_dcsx_dcsx() = default;
public:
    static std::unique_ptr<submatrix_dcsx_dcsx<T,I>> make();
public:
    void set_bounds(size_t row_start_, size_t row_end_, size_t col_start_, size_t col_end_);
    void set_matrix_src(MatrixCsxView_new<T,I> * M_src_);
    void set_matrix_dst(MatrixCsxView_new<T,I> * M_dst_);
    void preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_dst_nnz();
    size_t get_wss_tmp_perform();
    void perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform);
protected:
    size_t row_start = 0;
    size_t row_end = 0;
    size_t col_start = 0;
    size_t col_end = 0;
    size_t primary_start = 0;
    size_t primary_end = 0;
    size_t secdary_start = 0;
    size_t secdary_end = 0;
    MatrixCsxView_new<T,I> * M_src = nullptr;
    MatrixCsxView_new<T,I> * M_dst = nullptr;
    size_t dst_nnz = 0;
    size_t wss_tmp_perform = 0;
    bool called_set_bounds = false;
    bool called_preprocess = false;
protected:
    virtual void internal_preprocess_submit(gpu::mgm::queue & /*q*/, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess) { eslog::error("missing override method in derived type\n"); }
    virtual void internal_perform_submit(gpu::mgm::queue & /*q*/, AllocatorSinglePointer_new * /*ator_tmp_perform*/) { eslog::error("missing override method in derived type\n"); }
};



}
}
}

#endif /* SRC_GPU_OPERATIONS_SUBMATRIX_DCSX_DCSX_H */
