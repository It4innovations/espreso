
#ifndef SRC_GPU_OPERATIONS_TRSM_HCSX_DDNY_DDNY_TRI_H
#define SRC_GPU_OPERATIONS_TRSM_HCSX_DDNY_DDNY_TRI_H

#include "math/primitives_new/matrix_csx_view_new.h"
#include "math/primitives_new/matrix_dense_view_new.h"
#include "math/primitives_new/vector_dense_view_new.h"
#include "math/primitives_new/allocator_new.h"
#include "gpu/gpu_management.h"
#include "gpu/gpu_spblas.h"
#include "gpu/gpu_dnblas.h"
#include "gpu/operations/auxiliary/trsm_hcsx_ddny_tri_splitrhs.h"
#include "gpu/operations/auxiliary/trsm_hcsx_ddny_tri_splitfactor.h"
#include "gpu/operations/auxiliary/trsm_hcsx_ddny_tri_splitfactor2.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
class trsm_hcsx_ddny_tri
{
    // solve A * X = B
public:
    struct config
    {
        char strategy = '_'; // split Rhs, split Factor
        struct {
            char algorithm = '_'; // Uniform, Minimum work
            int parameter = 0; // meaning depends on algorithm
        } partition;
        struct {
            char factor_order_sp = '_'; // Rowmajor, Colmajor
            char factor_order_dn = '_'; // Rowmajor, Colmajor
            char spdn_criteria = '_'; // Sparse only, Dense only, fraction of Chunks is sparse, fraction of siZe is sparse, densiTy of factor part
            double spdn_param = 0;
        } splitrhs;
        struct {
            char gpu_factor_order = '_';
            char trsm_factor_spdn = '_'; // Sparse, Dense
            char trsm_factor_order = '_'; // Rowmajor, Colmajor
            char gemm_factor_prune = '_'; // No, Rows only, Cols only, All
            char gemm_factor_order_sp = '_'; // Rowmajor, Colmajor
            char gemm_factor_order_dn = '_'; // Rowmajor, Colmajor
            char gemm_spdn_criteria = '_'; // Sparse only, Dense only, fraction of Chunks is sparse, fraction of siZe is sparse, densiTy of factor part
            double gemm_spdn_param = 0;
        } splitfactor;
    };
public:
    trsm_hcsx_ddny_tri() = default;
    trsm_hcsx_ddny_tri(const trsm_hcsx_ddny_tri &) = delete;
    trsm_hcsx_ddny_tri(trsm_hcsx_ddny_tri &&) = delete;
    trsm_hcsx_ddny_tri & operator=(const trsm_hcsx_ddny_tri &) = delete;
    trsm_hcsx_ddny_tri & operator=(trsm_hcsx_ddny_tri &&) = delete;
    ~trsm_hcsx_ddny_tri() = default;
private:
    void setup_config();
public:
    void set_handles(gpu::spblas::handle spblas_handle_, gpu::dnblas::handle dnblas_handle_);
    void set_matrix_h_L(MatrixCsxView_new<T,I> * h_L_);
    void set_matrix_d_X(MatrixDenseView_new<T> * d_X_);
    void set_X_pattern(MatrixCsxView_new<T,I> * h_X_pattern_);
    void preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_wss_tmp_perform();
    void perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform);
private:
    config cfg;
    gpu::spblas::handle handle_spblas;
    gpu::dnblas::handle handle_dnblas;
    MatrixCsxView_new<T,I> * h_L = nullptr;
    MatrixDenseView_new<T> * d_X = nullptr;
    MatrixCsxView_new<T,I> * h_X_pattern = nullptr;
    size_t wss_tmp_perform = 0;
    bool called_set_handles = false;
    bool called_calc_X_pattern = false;
    bool called_preprocess = false;
private:
    size_t wss_tmp_perform_overlap = 0;
    std::unique_ptr<trsm_hcsx_ddny_tri_splitrhs<T,I>> trsm_splitrhs;
    std::unique_ptr<trsm_hcsx_ddny_tri_splitfactor<T,I>> trsm_splitfactor;
    std::unique_ptr<trsm_hcsx_ddny_tri_splitfactor2<T,I>> trsm_splitfactor2;
};




}
}
}



#endif /* SRC_GPU_OPERATIONS_TRSM_HCSX_DDNY_DDNY_TRI_H */
