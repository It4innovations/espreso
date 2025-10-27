
#ifndef SRC_GPU_OPERATIONS_HERK_DDNX_DDNY_TRI_H
#define SRC_GPU_OPERATIONS_HERK_DDNX_DDNY_TRI_H

#include "math/primitives_new/allocator_new.h"
#include "math/primitives_new/matrix_dense_view_new.h"
#include "math/primitives_new/vector_dense_data_new.h"
#include "gpu/gpu_management.h"
#include "gpu/gpu_dnblas.h"
#include "math/wrappers/math.blas.h"
#include "gpu/operations/auxiliary/gpu_herk_tri_chunk_stairs.h"
#include "gpu/operations/auxiliary/gpu_herk_tri_chunk_squares.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
class herk_ddnx_ddny_tri
{
    // C = alpha * A * Ah + beta * C
    // C = alpha * Ah * A + beta * C
public:
    struct config
    {
        char strategy = '_'; // sTairs, sQuares
        char partition_algorithm = '_'; // Uniform, Minimal work
        int partition_parameter = 0; // depends on algorithm
    };
    using Treal = utils::remove_complex_t<T>;
public:
    herk_ddnx_ddny_tri() = default;
    herk_ddnx_ddny_tri(const herk_ddnx_ddny_tri &) = delete;
    herk_ddnx_ddny_tri(herk_ddnx_ddny_tri &&) = delete;
    herk_ddnx_ddny_tri & operator=(const herk_ddnx_ddny_tri &) = delete;
    herk_ddnx_ddny_tri & operator=(herk_ddnx_ddny_tri &&) = delete;
    ~herk_ddnx_ddny_tri() = default;
private:
    void setup_config();
public:
    void set_handles(gpu::mgm::queue q_, gpu::dnblas::handle dnblas_handle_);
    void set_matrix_d_A(MatrixDenseView_new<T> * d_A_);
    void set_matrix_d_C(MatrixDenseView_new<T> * d_C_);
    void set_h_A_pattern(MatrixCsxView_new<T,I> * h_A_pattern_);
    void set_coefficients(Treal alpha_, Treal beta_);
    void set_mode(math::blas::herk_mode mode_);
    void preprocess_submit(Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_wss_tmp_perform();
    void perform_submit(AllocatorSinglePointer_new * ator_tmp_perform);
private:
    config cfg;
    gpu::mgm::queue q;
    gpu::dnblas::handle handle_dnblas;
    MatrixDenseView_new<T> * d_A = nullptr;
    MatrixDenseView_new<T> * d_C = nullptr;
    MatrixCsxView_new<T,I> * h_A_pattern = nullptr;
    Treal alpha = Treal{1};
    Treal beta = Treal{0};
    math::blas::herk_mode mode;
    size_t wss_tmp_perform = 0;
    bool called_set_handles = false;
    bool called_set_mode = false;
    bool called_preprocess = false;
private:
    MatrixDenseView_new<T> d_A_reordered;
    MatrixDenseView_new<T> * d_A_left = nullptr;
    MatrixDenseView_new<T> * d_A_top = nullptr;
    size_t n = 0;
    size_t k = 0;
    VectorDenseData_new<I> h_A_pivots;
    VectorDenseData_new<I> h_A_trails;
    VectorDenseData_new<size_t> partition;
    size_t num_chunks;
    std::vector<gpu_herk_tri_chunk_stairs<T,I>> op_chunks_stairs;
    std::vector<gpu_herk_tri_chunk_squares<T,I>> op_chunks_squares;
    MatrixDenseView_new<T> d_A_top_dummy;
    std::unique_ptr<herk_ddnx_ddny<T>> op_scale_C;
};



}
}
}

#endif /* SRC_GPU_OPERATIONS_HERK_DDNX_DDNY_TRI_H */
