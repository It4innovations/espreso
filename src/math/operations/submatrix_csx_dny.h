
#ifndef SRC_MATH_OPERATIONS_SUBMATRIX_CSX_DNY_H
#define SRC_MATH_OPERATIONS_SUBMATRIX_CSX_DNY_H

#include "math/primitives_new/matrix_csx_view_new.h"
#include "math/primitives_new/matrix_dense_data_new.h"
#include "math/primitives_new/vector_dense_data_new.h"



namespace espreso {
namespace math {
namespace operations {



template<typename T, typename I>
class submatrix_csx_dny
{
public:
    submatrix_csx_dny() = default;
    submatrix_csx_dny(const submatrix_csx_dny &) = delete;
    submatrix_csx_dny(submatrix_csx_dny &&) = default;
    submatrix_csx_dny & operator=(const submatrix_csx_dny &) = delete;
    submatrix_csx_dny & operator=(submatrix_csx_dny &&) = default;
    ~submatrix_csx_dny() = default;
public:
    void set_matrix_src(MatrixCsxView_new<T,I> * M_src_);
    void set_matrix_dst(MatrixDenseView_new<T> * M_dst_);
    void set_bounds(size_t row_start_, size_t row_end_, size_t col_start_, size_t col_end_);
    void preprocess();
    void perform_zerofill();
    void perform_copyvals();
    void perform_all();
private:
    template<bool equal_order> void perform_copyvals_internal();
private:
    MatrixCsxView_new<T,I> * M_src = nullptr;
    MatrixDenseView_new<T> * M_dst = nullptr;
    size_t row_start = 0;
    size_t row_end = 0;
    size_t col_start = 0;
    size_t col_end = 0;
private:
    bool called_set_bounds = false;
    bool called_preprocess = false;
private:
    VectorDenseData_new<I> map_ipi_start;
    VectorDenseData_new<I> map_ipi_end;
};



}
}
}

#endif /* SRC_MATH_OPERATIONS_SUBMATRIX_CSX_DNY_H */
