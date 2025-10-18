
#ifndef SRC_MATH_OPERATIONS_SUBMATRIX_CSX_CSY_H
#define SRC_MATH_OPERATIONS_SUBMATRIX_CSX_CSY_H

#include "math/primitives_new/matrix_csx_view_new.h"
#include "math/primitives_new/matrix_dense_data_new.h"
#include "math/primitives_new/vector_dense_data_new.h"



namespace espreso {
namespace math {
namespace operations {



template<typename T, typename I>
class submatrix_csx_csy
{
public:
    submatrix_csx_csy() = default;
    submatrix_csx_csy(const submatrix_csx_csy &) = delete;
    submatrix_csx_csy(submatrix_csx_csy &&) = default;
    submatrix_csx_csy & operator=(const submatrix_csx_csy &) = delete;
    submatrix_csx_csy & operator=(submatrix_csx_csy &&) = default;
    ~submatrix_csx_csy() = default;
public:
    void set_matrix_src(MatrixCsxView_new<T,I> * M_src_);
    void set_matrix_dst(MatrixCsxView_new<T,I> * M_dst_);
    void set_dst_order(char dst_order_);
    void set_bounds(size_t row_start_, size_t row_end_, size_t col_start_, size_t col_end_);
    void preprocess();
    size_t get_dst_nnz();
    void perform();
private:
    void perform_none();
    void perform_primary();
    void perform_secdary();
    void perform_both();
private:
    MatrixCsxView_new<T,I> * M_src = nullptr;
    MatrixCsxView_new<T,I> * M_dst = nullptr;
    size_t row_start = 0;
    size_t row_end = 0;
    size_t col_start = 0;
    size_t col_end = 0;
    char dst_order = '_';
    bool prune_rows = false;
    bool prune_cols = false;
private:
    bool called_set_dst_order = false;
    bool called_set_bounds = false;
    bool called_preprocess = false;
private:
    bool same_order = false;
    VectorDenseData_new<I> map_ipi_start;
    VectorDenseData_new<I> map_ipi_end;
    VectorDenseData_new<I> dst_ptrs;
    size_t dst_nnz = 0;
};



}
}
}

#endif /* SRC_MATH_OPERATIONS_SUBMATRIX_CSX_CSY_H */
