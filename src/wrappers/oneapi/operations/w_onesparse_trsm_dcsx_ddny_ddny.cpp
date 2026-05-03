
#ifdef HAVE_ONEAPI

#include "wrappers/oneapi/operations/w_onesparse_trsm_dcsx_ddny_ddny.h"

#include "wrappers/oneapi/common_onesparse.h"
#include "wrappers/oneapi/common_oneblas.h"
#include "wrappers/oneapi/common_oneapi_mgm.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
w_onesparse_trsm_dcsx_ddny_ddny<T,I>::w_onesparse_trsm_dcsx_ddny_ddny() = default;



template<typename T, typename I>
w_onesparse_trsm_dcsx_ddny_ddny<T,I>::~w_onesparse_trsm_dcsx_ddny_ddny() = default;



template<typename T, typename I>
char w_onesparse_trsm_dcsx_ddny_ddny<T,I>::internal_get_native_place()
{
    return 'O';
}



template<typename T, typename I>
void w_onesparse_trsm_dcsx_ddny_ddny<T,I>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    if(B->nrows == 0 || B->ncols == 0) {
        return;
    }

    size_t wss_A_tmp = 0;
    size_t wss_reorder_A = 0;
    size_t wss_B_tmp = 0;

    if(A->order != 'R') {
        A_tmp.set(A->nrows, A->ncols, A->nnz, 'R', gpu::mgm::get_natural_pitch_align());
        A_tmp.prop = A->prop;
        wss_A_tmp = A_tmp.get_memory_impact();

        op_reorder_A = convert_dcsx_dcsy<T,I>::make();
        op_reorder_A->set_matrix_src(A);
        op_reorder_A->set_matrix_dst(&A_tmp);
        op_reorder_A->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        wss_reorder_A = op_reorder_A->get_wss_tmp_perform();
    }

    if(place == 'I') {
        B_tmp.set(B->nrows, B->ncols, B->order, gpu::mgm::get_natural_pitch_align());
        wss_B_tmp = B_tmp.get_memory_impact();
    }

    wss_tmp_perform = wss_A_tmp + std::max(wss_reorder_A, wss_B_tmp);
}



template<typename T, typename I>
void w_onesparse_trsm_dcsx_ddny_ddny<T,I>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    // my contract allows the user to change sparse matrix values in between calls
    //   this function should then "notice" changes in the values
    // onemkl::sparse contract forbids changing sparse matrix values while they are in the handle
    // so I have to create and destroy the sparse matrix handle with every call
    // furthermore, regarding optimize_trsm:
    // according to some benchmarks, it is not worth it, no change in execution time
    // I need new values in the sparse matrix with every call
    // no update_matrix function, so optimize before every call
    // so it makes no sense to optimize at all

    if(B->nrows == 0 || B->ncols == 0) {
        return;
    }

    AllocatorArena_new ator_A_tmp(ator_tmp_perform);
    AllocatorSinglePointer_new ator_rest(ator_tmp_perform);
    {
        void * ws_tmp = ator_tmp_perform->get_pointer();
        size_t mem_used_for_A_tmp = 0;
        if(A->order != 'R') {
            mem_used_for_A_tmp = A_tmp.get_memory_impact();
            ator_A_tmp.set(ws_tmp, A_tmp.get_memory_impact());
            ws_tmp = utils::pointer_advance(ws_tmp, A_tmp.get_memory_impact());
        }
        ator_rest.set(ws_tmp, ator_tmp_perform->get_capacity() - mem_used_for_A_tmp);
    }

    MatrixDenseView_new<T> * B_to_use = B;
    MatrixCsxView_new<T,I> * A_to_use = A;

    if(A->order != 'R') {
        A_tmp.alloc(&ator_A_tmp);
        A_to_use = &A_tmp;
        op_reorder_A->perform_submit(q, &ator_rest);
    }

    if(place == 'I') {
        B_tmp.alloc(&ator_rest);
        B_to_use = &B_tmp;
        oneblas::row_major::omatcopy(q->q, onemkl::transpose::nontrans, B->get_size_primary(), B->get_size_secdary(), T{1}, B->vals, B->ld, B_tmp.vals, B_tmp.ld);
    }

    onesparse::matrix_handle_t handle_A;
    onesparse::init_matrix_handle(&handle_A);
    onesparse::set_csr_data(q->q, handle_A, A_to_use->get_size_primary(), A_to_use->get_size_secdary(), A_to_use->nnz, oneapi::mkl::index_base::zero, A_to_use->ptrs, A_to_use->idxs, A_to_use->vals);

    auto layout = ((X->order == 'R') ? onemkl::layout::row_major : onemkl::layout::col_major);
    auto uplo = ((A_to_use->prop.uplo == 'L') ? onemkl::uplo::lower : onemkl::uplo::upper);
    auto diag = ((A_to_use->prop.diag == 'U') ? onemkl::diag::unit : onemkl::diag::nonunit);

    // sometimes this takes an eternity to complete, but it usually completes, eventually
    onesparse::trsm(q->q, layout, onemkl::transpose::nontrans, onemkl::transpose::nontrans, uplo, diag, T{1}, handle_A, B_to_use->vals, X->ncols, B_to_use->ld, X->vals, X->ld);

    onesparse::release_matrix_handle(q->q, &handle_A);

    if(place == 'I') {
        B_tmp.free();
    }
    if(A->order != 'R') {
        A_tmp.free();
    }
}



#define INSTANTIATE_T_I(T,I) \
template class w_onesparse_trsm_dcsx_ddny_ddny<T,I>;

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

#endif
