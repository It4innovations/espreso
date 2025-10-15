
#ifndef SRC_MATH_OPERATIONS_SUBMATRIX_CSX_DNY_PRUNE_H
#define SRC_MATH_OPERATIONS_SUBMATRIX_CSX_DNY_PRUNE_H

#include "math/primitives_new/matrix_csx_view_new.h"
#include "math/primitives_new/matrix_dense_data_new.h"
#include "math/primitives_new/vector_dense_data_new.h"



namespace espreso {
namespace math {
namespace operations {



template<typename T, typename I>
class submatrix_csx_dny_prune
{
public:
    submatrix_csx_dny_prune() = default;
    submatrix_csx_dny_prune(const submatrix_csx_dny_prune &) = delete;
    submatrix_csx_dny_prune(submatrix_csx_dny_prune &&) = default;
    submatrix_csx_dny_prune & operator=(const submatrix_csx_dny_prune &) = delete;
    submatrix_csx_dny_prune & operator=(submatrix_csx_dny_prune &&) = default;
    ~submatrix_csx_dny_prune() = default;
public:
    void set_matrix_src(MatrixCsxView_new<T,I> * M_src_);
    void set_matrix_dst(MatrixDenseView_new<T> * M_dst_);
    void set_bounds(size_t row_start_, size_t row_end_, size_t col_start_, size_t col_end_);
    void set_pruning(bool prune_rows_, bool prune_cols_);
    void preprocess();
    size_t get_dst_nrows();
    size_t get_dst_ncols();
    void get_nonempty_rows(VectorDenseView_new<I> & nonempty_rows);
    void get_nonempty_cols(VectorDenseView_new<I> & nonempty_cols);
    void perform();
private:
    void get_nonempty_primary(VectorDenseView_new<I> & nonempty_primary);
    void get_nonempty_secdary(VectorDenseView_new<I> & nonempty_secdary);
    template<bool equal_order> void perform_values_none();
    template<bool equal_order> void perform_values_primary();
    template<bool equal_order> void perform_values_secdary();
    template<bool equal_order> void perform_values_both();
private:
    MatrixCsxView_new<T,I> * M_src = nullptr;
    MatrixDenseView_new<T> * M_dst = nullptr;
    size_t row_start = 0;
    size_t row_end = 0;
    size_t col_start = 0;
    size_t col_end = 0;
    bool prune_rows = false;
    bool prune_cols = false;
private:
    bool called_set_bounds = false;
    bool called_set_pruning = false;
    bool called_preprocess = false;
private:
    bool prune_primary = false;
    bool prune_secdary = false;
    VectorDenseData_new<I> map_ipp_ipi; // defines the pruned submatrix within the classic submatrix
    VectorDenseData_new<I> map_isp_isi; // defines the pruned submatrix within the classic submatrix
    VectorDenseData_new<I> map_ipp_start; // for each pruned primary, indicates the start index within the idxs and vals arrays in M_src
    VectorDenseData_new<I> map_ipp_end;   // for each pruned primary, indicates the end   index within the idxs and vals arrays in M_src
    VectorDenseData_new<I> map_isi_isp; // inverse of map_isp_isi
    size_t dst_nrows = 0;
    size_t dst_ncols = 0;
};



}
}
}

#endif /* SRC_MATH_OPERATIONS_SUBMATRIX_CSX_DNY_PRUNE_H */
