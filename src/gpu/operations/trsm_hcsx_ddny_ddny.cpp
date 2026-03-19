
#include "gpu/operations/trsm_hcsx_ddny_ddny.h"

#include "basis/utilities/stacktimer.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
void trsm_hcsx_ddny_ddny<T,I>::set_config(char spdn_A_)
{
    if(called_set_config) eslog::error("config is already set\n");

    spdn_A = spdn_A_;

    called_set_config = true;
}



template<typename T, typename I>
void trsm_hcsx_ddny_ddny<T,I>::set_handles(gpu::spblas::handle handle_spblas_, gpu::dnblas::handle handle_dnblas_)
{
    if(called_set_handles) eslog::error("handles are already set\n");

    handle_spblas = handle_spblas_;
    handle_dnblas = handle_dnblas_;

    called_set_handles = true;
}



template<typename T, typename I>
void trsm_hcsx_ddny_ddny<T,I>::set_matrix_h_A(MatrixCsxView_new<T,I> * h_A_)
{
    if(!called_set_handles) eslog::error("handles are not set\n");
    if(h_A != nullptr) eslog::error("matrix h_A is already set\n");
    if(h_A_ == nullptr) eslog::error("h_A cannot be nullptr\n");

    h_A = h_A_;
}



template<typename T, typename I>
void trsm_hcsx_ddny_ddny<T,I>::set_matrix_d_X(MatrixDenseView_new<T> * d_X_)
{
    if(!called_set_handles) eslog::error("handles are not set\n");
    if(d_X != nullptr) eslog::error("matrix d_X is already set\n");
    if(d_X_ == nullptr) eslog::error("d_X cannot be nullptr\n");

    d_X = d_X_;
}



template<typename T, typename I>
void trsm_hcsx_ddny_ddny<T,I>::set_matrix_d_B(MatrixDenseView_new<T> * d_B_)
{
    if(!called_set_handles) eslog::error("handles are not set\n");
    if(d_B != nullptr) eslog::error("matrix d_B is already set\n");
    if(d_B_ == nullptr) eslog::error("d_B cannot be nullptr\n");

    d_B = d_B_;
}



template<typename T, typename I>
void trsm_hcsx_ddny_ddny<T,I>::preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    stacktimer::push("trsm_hcsx_ddny_ddny::preprocess_submit");

    if(!called_set_config) eslog::error("config is not set\n");
    if(!called_set_handles) eslog::error("handles are not set\n");
    if(called_preprocess) eslog::error("preprocess has already been called\n");
    if(h_A == nullptr) eslog::error("matrix h_A is not set\n");
    if(d_X == nullptr) eslog::error("matrix d_X is not set\n");
    if(d_B == nullptr) eslog::error("matrix d_B is not set\n");
    if(!h_A->ator->is_data_accessible_cpu()) eslog::error("matrix h_A must be cpu-accessible\n");
    if(!d_X->ator->is_data_accessible_gpu()) eslog::error("matrix d_X must be gpu-accessible\n");
    if(!d_B->ator->is_data_accessible_gpu()) eslog::error("matrix d_B must be gpu-accessible\n");
    if(h_A->nrows != h_A->ncols) eslog::error("matrix A is not square\n");
    if(d_X->nrows != d_B->nrows || d_X->ncols != d_B->ncols) eslog::error("X and B matrix sizes dont match\n");
    if(d_X->order != d_B->order) eslog::error("X and B order does not match\n");
    if(h_A->nrows != d_B->nrows) eslog::error("incompatible matrices\n");
    if(h_A->prop.uplo != 'L' && h_A->prop.uplo != 'U') eslog::error("matrix h_A has wrong uplo\n");

    ator_tmp_linear.set_wrapper(ator_tmp_preprocess);

    d_A_sp.set(h_A->nrows, h_A->ncols, h_A->nnz, h_A->order, &ator_tmp_linear);
    d_A_sp.prop.uplo = h_A->prop.uplo;
    d_A_sp.prop.diag = h_A->prop.diag;
    wss_tmp_perform_linear += d_A_sp.get_memory_impact();
    d_A_sp.alloc();
    gpu::mgm::copy_submit(q, *h_A, d_A_sp, true, false);

    if(spdn_A == 'D') {
        d_A_dn.set(d_A_sp.nrows, d_A_sp.ncols, d_A_sp.order, &ator_tmp_linear);
        d_A_dn.prop.uplo = h_A->prop.uplo;
        d_A_dn.prop.diag = h_A->prop.diag;
        wss_tmp_perform_linear += d_A_dn.get_memory_impact();
    }

    if(spdn_A == 'D') {
        op_d_sp2dn_A = convert_dcsx_ddny<T,I>::make();
        op_d_sp2dn_A->set_handles(handle_spblas);
        op_d_sp2dn_A->set_matrix_src(&d_A_sp);
        op_d_sp2dn_A->set_matrix_dst(&d_A_dn);
        op_d_sp2dn_A->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        wss_tmp_perform_overlap = std::max(wss_tmp_perform_overlap, op_d_sp2dn_A->get_wss_tmp_perform());
    }

    if(spdn_A == 'S') {
        op_d_inner_trsm_sp = trsm_dcsx_ddny_ddny<T,I>::make();
        op_d_inner_trsm_sp->set_handles(handle_spblas);
        op_d_inner_trsm_sp->set_matrix_A(&d_A_sp);
        op_d_inner_trsm_sp->set_matrix_X(d_X);
        op_d_inner_trsm_sp->set_matrix_B(d_B);
        op_d_inner_trsm_sp->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        wss_tmp_perform_overlap = std::max(wss_tmp_perform_overlap, op_d_inner_trsm_sp->get_wss_tmp_perform());
    }
    if(spdn_A == 'D') {
        op_d_inner_trsm_dn = trsm_ddnx_ddny<T>::make();
        op_d_inner_trsm_dn->set_handles(handle_dnblas);
        op_d_inner_trsm_dn->set_matrix_A(&d_A_dn);
        op_d_inner_trsm_dn->set_matrix_X(d_X);
        op_d_inner_trsm_dn->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        wss_tmp_perform_overlap = std::max(wss_tmp_perform_overlap, op_d_inner_trsm_dn->get_wss_tmp_perform());
    }

    wss_tmp_perform = wss_tmp_perform_linear + wss_tmp_perform_overlap;

    d_A_sp.free();
    ator_tmp_linear.unset_wrapper();

    called_preprocess = true;

    stacktimer::pop();
}



template<typename T, typename I>
size_t trsm_hcsx_ddny_ddny<T,I>::get_wss_tmp_perform()
{
    if(!called_preprocess) eslog::error("preprocess was not called\n");

    return wss_tmp_perform;
}



template<typename T, typename I>
void trsm_hcsx_ddny_ddny<T,I>::perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    stacktimer::push("trsm_hcsx_ddny_ddny::perform_submit");

    if(!called_preprocess) eslog::error("preprocess has not been called\n");
    if(ator_tmp_perform->get_capacity() < wss_tmp_perform) eslog::error("insufficient tmp allocator capacity\n");

    void * ws_tmp_perform = ator_tmp_perform->alloc(wss_tmp_perform);
    AllocatorArena_new ator_tmp_perform_arena(ator_tmp_perform, ws_tmp_perform, wss_tmp_perform);
    void * ws_tmp_perform_linear = ator_tmp_perform_arena.alloc(wss_tmp_perform_linear);
    void * ws_tmp_perform_overlap = ator_tmp_perform_arena.alloc(wss_tmp_perform_overlap);
    AllocatorArena_new ator_tmp_perform_linear_arena(&ator_tmp_perform_arena, ws_tmp_perform_linear, wss_tmp_perform_linear);
    AllocatorSinglePointer_new ator_tmp_perform_overlap(&ator_tmp_perform_arena, ws_tmp_perform_overlap, wss_tmp_perform_overlap);
    ator_tmp_linear.set_wrapper(&ator_tmp_perform_linear_arena);

    d_A_sp.alloc();
    if(spdn_A == 'D') {
        d_A_dn.alloc();
    }

    gpu::mgm::copy_submit(q, *h_A, d_A_sp, true, true);

    if(spdn_A == 'D') {
        op_d_sp2dn_A->perform_submit(q, &ator_tmp_perform_overlap);
    }

    if(spdn_A == 'S') {
        op_d_inner_trsm_sp->perform_submit(q, &ator_tmp_perform_overlap);
    }
    if(spdn_A == 'D') {
        op_d_inner_trsm_dn->perform_submit(q, &ator_tmp_perform_overlap);
    }

    d_A_sp.free();
    d_A_dn.free();

    ator_tmp_linear.unset_wrapper();
    ator_tmp_perform_arena.free(ws_tmp_perform_linear);
    ator_tmp_perform_arena.free(ws_tmp_perform_overlap);
    ator_tmp_perform->free(ws_tmp_perform);

    stacktimer::pop();
}



#define INSTANTIATE_T_I(T,I) \
template class trsm_hcsx_ddny_ddny<T,I>;

    #define INSTANTIATE_T(T) \
    INSTANTIATE_T_I(T,int32_t) \
    /* INSTANTIATE_T_I(T,int64_t) */

        #define INSTANTIATE \
        /* INSTANTIATE_T(float) */ \
        INSTANTIATE_T(double) \
        /* INSTANTIATE_T(std::complex<float>) */ \
        INSTANTIATE_T(std::complex<double>)

            INSTANTIATE

        #undef INSTANTIATE
    #undef INSTANTIATE_T
#undef INSTANTIATE_T_I



}
}
}
