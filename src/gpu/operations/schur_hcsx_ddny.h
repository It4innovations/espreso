
#ifndef SRC_GPU_OPERATIONS_SC_HCSX_DDNY_H
#define SRC_GPU_OPERATIONS_SC_HCSX_DDNY_H

#include "gpu/gpu_management.h"
#include "gpu/gpu_spblas.h"
#include "gpu/gpu_dnblas.h"
#include "math/primitives_new/allocator_new.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
class schur_hcsx_ddny
{
public:
    using Treal = utils::remove_complex_t<T>;
    enum struct implementation_selector
    {
        autoselect,
        manual_simple,
        triangular
    };
protected:
    schur_hcsx_ddny() = default;
public:
    schur_hcsx_ddny(const schur_hcsx_ddny &) = delete;
    schur_hcsx_ddny(schur_hcsx_ddny &&) = default;
    schur_hcsx_ddny & operator=(const schur_hcsx_ddny &) = delete;
    schur_hcsx_ddny & operator=(schur_hcsx_ddny &&) = default;
    virtual ~schur_hcsx_ddny() = default;
public:
    static std::unique_ptr<schur_hcsx_ddny<T,I>> make(implementation_selector is = implementation_selector::autoselect);
    virtual const char * get_name() { return "UNDEFINED"; }
public:
    void set_handles(gpu::spblas::handle spblas_handle_, gpu::dnblas::handle dnblas_handle_);
    void set_coefficients(Treal alpha_);
    void set_matrix(MatrixCsxView_new<T,I> * h_A11_, MatrixCsxView_new<T,I> * h_A12_, MatrixCsxView_new<T,I> * h_A21_, MatrixCsxView_new<T,I> * h_A22_);
    void set_matrix(MatrixCsxView_new<T,I> * h_A_, size_t size_sc_);
    void set_sc(MatrixDenseView_new<T> * d_sc_);
    void set_need_solve_A11(bool need_solve_A11_);
    void preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess);
    size_t get_wss_tmp_perform();
    void perform_1();
    void perform_2();
    void perform_3_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform);
    void solve_A11(VectorDenseView_new<T> & rhs, VectorDenseView_new<T> & sol);
    void solve_A11(MatrixDenseView_new<T> & rhs, MatrixDenseView_new<T> & sol);
protected:
    gpu::spblas::handle handle_spblas;
    gpu::dnblas::handle handle_dnblas;
    MatrixCsxView_new<T,I> * h_A11 = nullptr;
    MatrixCsxView_new<T,I> * h_A12 = nullptr;
    MatrixCsxView_new<T,I> * h_A21 = nullptr;
    MatrixCsxView_new<T,I> * h_A22 = nullptr;
    MatrixCsxView_new<T,I> * h_A = nullptr;
    MatrixDenseView_new<T> * d_sc = nullptr;
    Treal alpha = Treal{1};
    bool need_solve_A11 = false;
    bool called_set_handles = false;
    char called_set_matrix = '_';
    bool called_preprocess = false;
    char called_perform = '0';
    size_t wss_tmp_perform = 0;
protected:
    size_t size_matrix = 0;
    size_t size_sc = 0;
    size_t size_A11 = 0;
    bool is_matrix_hermitian = false;
protected:
    virtual void internal_preprocess_submit(gpu::mgm::queue & /*q*/, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/) { eslog::error("missing override method in derived type\n"); };
    virtual void internal_perform_1() { eslog::error("missing override method in derived type\n"); };
    virtual void internal_perform_2() { eslog::error("missing override method in derived type\n"); };
    virtual void internal_perform_3_submit(gpu::mgm::queue & /*q*/, AllocatorSinglePointer_new * /*ator_tmp_perform*/) { eslog::error("missing override method in derived type\n"); };
    virtual void internal_solve_A11(VectorDenseView_new<T> & /*rhs*/, VectorDenseView_new<T> & /*sol*/) { eslog::error("missing override method in derived type\n"); };
    virtual void internal_solve_A11(MatrixDenseView_new<T> & /*rhs*/, MatrixDenseView_new<T> & /*sol*/) { eslog::error("missing override method in derived type\n"); };
};



}
}
}

#endif /* SRC_GPU_OPERATIONS_SC_HCSX_DDNY_H */
