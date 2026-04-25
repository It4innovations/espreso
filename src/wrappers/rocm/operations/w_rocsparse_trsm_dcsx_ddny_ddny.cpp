
#ifdef HAVE_ROCM

#include "wrappers/rocm/operations/w_rocsparse_trsm_dcsx_ddny_ddny.h"

#include "wrappers/rocm/common_rocsparse.h"
#include "wrappers/rocm/common_rocm_mgm.h"



namespace espreso {
namespace gpu {
namespace operations {



struct w_rocsparse_trsm_dcsx_ddny_ddny_data
{
    rocsparse_spmat_descr descr_A;
    rocsparse_dnmat_descr descr_X;
    rocsparse_dnmat_descr descr_B;
    rocsparse_operation op_A;
    rocsparse_operation op_B;
    rocsparse_spsm_alg alg;
    size_t wss_tmp_spsm = 0;
};

static std::mutex global_rocsparse_trsm_perform_mutex;



template<typename T, typename I>
w_rocsparse_trsm_dcsx_ddny_ddny<T,I>::w_rocsparse_trsm_dcsx_ddny_ddny() {}



template<typename T, typename I>
w_rocsparse_trsm_dcsx_ddny_ddny<T,I>::~w_rocsparse_trsm_dcsx_ddny_ddny()
{
    if(data) {
        CHECK(rocsparse_destroy_spmat_descr(data->descr_A));
        CHECK(rocsparse_destroy_dnmat_descr(data->descr_X));
        CHECK(rocsparse_destroy_dnmat_descr(data->descr_B));
    }
}



template<typename T, typename I>
char w_rocsparse_trsm_dcsx_ddny_ddny<T,I>::internal_get_native_place()
{
    return 'O';
}



template<typename T, typename I>
void w_rocsparse_trsm_dcsx_ddny_ddny<T,I>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * /*ator_persistent*/, Allocator_new * ator_tmp_preprocess)
{
    if(A->nrows == 0 || X->ncols == 0) {
        return;
    }

    data = std::make_unique<w_rocsparse_trsm_dcsx_ddny_ddny_data>();

#if HIP_VERSION_MAJOR > 6 || (HIP_VERSION_MAJOR == 6 && HIP_VERSION_MINOR >= 2)
    T * dummyptr_T = (T*)(sizeof(T));
    if(A->order == 'R') CHECK(rocsparse_create_csr_descr(&data->descr_A, A->nrows, A->ncols, A->nnz, A->ptrs, A->idxs, A->vals, get_rocsparse_index_type<I>(), get_rocsparse_index_type<I>(), rocsparse_index_base_zero, get_rocsparse_data_type<T>()));
    if(A->order == 'C') CHECK(rocsparse_create_csr_descr(&data->descr_A, A->ncols, A->nrows, A->nnz, A->ptrs, A->idxs, A->vals, get_rocsparse_index_type<I>(), get_rocsparse_index_type<I>(), rocsparse_index_base_zero, get_rocsparse_data_type<T>()));
    if(B->order == 'R') CHECK(rocsparse_create_dnmat_descr(&data->descr_B, B->nrows, B->ncols, B->ld, dummyptr_T, get_rocsparse_data_type<T>(), rocsparse_order_row));
    if(B->order == 'C') CHECK(rocsparse_create_dnmat_descr(&data->descr_B, B->nrows, B->ncols, B->ld, dummyptr_T, get_rocsparse_data_type<T>(), rocsparse_order_column));
    if(X->order == 'R') CHECK(rocsparse_create_dnmat_descr(&data->descr_X, X->nrows, X->ncols, X->ld, dummyptr_T, get_rocsparse_data_type<T>(), rocsparse_order_row));
    if(X->order == 'C') CHECK(rocsparse_create_dnmat_descr(&data->descr_X, X->nrows, X->ncols, X->ld, dummyptr_T, get_rocsparse_data_type<T>(), rocsparse_order_column));

    rocsparse_fill_mode upper = rocsparse_fill_mode_upper;
    rocsparse_fill_mode lower = rocsparse_fill_mode_lower;
    rocsparse_diag_type unit = rocsparse_diag_type_unit;
    rocsparse_diag_type nonunit = rocsparse_diag_type_non_unit;
    // rocsparse_matrix_type triangular = rocsparse_matrix_type_triangular;
    rocsparse_storage_mode sorted = rocsparse_storage_mode_sorted;
    if((A->prop.uplo == 'L') == (A->order == 'R')) CHECK(rocsparse_spmat_set_attribute(data->descr_A, rocsparse_spmat_fill_mode, &lower, sizeof(lower)));
    if((A->prop.uplo == 'U') == (A->order == 'R')) CHECK(rocsparse_spmat_set_attribute(data->descr_A, rocsparse_spmat_fill_mode, &upper, sizeof(upper)));
    if(A->prop.diag == 'U') CHECK(rocsparse_spmat_set_attribute(data->descr_A, rocsparse_spmat_diag_type, &unit, sizeof(unit)));
    if(A->prop.diag == 'N') CHECK(rocsparse_spmat_set_attribute(data->descr_A, rocsparse_spmat_diag_type, &nonunit, sizeof(nonunit)));
    // if(fill != 'N') CHECK(rocsparse_spmat_set_attribute(data->descr_A, rocsparse_spmat_matrix_type, &triangular, sizeof(triangular)));
    CHECK(rocsparse_spmat_set_attribute(data->descr_A, rocsparse_spmat_storage_mode, &sorted, sizeof(sorted)));

    data->op_A = ((A->order == 'R') ? rocsparse_operation_none : rocsparse_operation_transpose);
    data->op_B = rocsparse_operation_none;
    data->alg = rocsparse_spsm_alg_default;

    T alpha = T{1};

    // todo: fake alloc from persistent allocator
    rocsparse_launch(handle_spblas, q, [&](){
        CHECK(rocsparse_spsm(handle_spblas->h, data->op_A, data->op_B, &alpha, data->descr_A, data->descr_B, data->descr_X, get_rocsparse_data_type<T>(), data->alg, rocsparse_spsm_stage_buffer_size, &data->wss_tmp_spsm, nullptr));
    });

    ator_tmp_preprocess->scope(data->wss_tmp_spsm, [&](void * ws_tmp_spsm){
        rocsparse_launch(handle_spblas, q, [&](){
            CHECK(rocsparse_spsm(handle_spblas->h, data->op_A, data->op_B, &alpha, data->descr_A, data->descr_B, data->descr_X, get_rocsparse_data_type<T>(), data->alg, rocsparse_spsm_stage_preprocess, &data->wss_tmp_spsm, ws_tmp_spsm));
        });
    });

    wss_tmp_perform = utils::round_up(data->wss_tmp_spsm, gpu::mgm::get_natural_pitch_align());
#else
    // older rocsparse assumes colmajor for both dense matrices
    // older rocsparse mistakenly thinks that trans_B is applied to both B and C
    // internally, it is performed in-place. B is copied into C, then in-place with C

    if(B->order != X->order) eslog::error("in rocsparse, B and X must have equal order\n");

    T * dummyptr_T = (T*)(sizeof(T));
    if(A->order == 'R') CHECK(rocsparse_create_csr_descr(&data->descr_A, A->nrows, A->ncols, A->nnz, A->ptrs, A->idxs, A->vals, get_rocsparse_index_type<I>(), get_rocsparse_index_type<I>(), rocsparse_index_base_zero, get_rocsparse_data_type<T>()));
    if(A->order == 'C') CHECK(rocsparse_create_csr_descr(&data->descr_A, A->ncols, A->nrows, A->nnz, A->ptrs, A->idxs, A->vals, get_rocsparse_index_type<I>(), get_rocsparse_index_type<I>(), rocsparse_index_base_zero, get_rocsparse_data_type<T>()));
    if(B->order == 'R') CHECK(rocsparse_create_dnmat_descr(&data->descr_B, B->ncols, B->nrows, B->ld, dummyptr_T, get_rocsparse_data_type<T>(), rocsparse_order_column));
    if(B->order == 'C') CHECK(rocsparse_create_dnmat_descr(&data->descr_B, B->nrows, B->ncols, B->ld, dummyptr_T, get_rocsparse_data_type<T>(), rocsparse_order_column));
    if(X->order == 'R') CHECK(rocsparse_create_dnmat_descr(&data->descr_X, X->ncols, X->nrows, X->ld, dummyptr_T, get_rocsparse_data_type<T>(), rocsparse_order_column));
    if(X->order == 'C') CHECK(rocsparse_create_dnmat_descr(&data->descr_X, X->nrows, X->ncols, X->ld, dummyptr_T, get_rocsparse_data_type<T>(), rocsparse_order_column));

    rocsparse_fill_mode upper = rocsparse_fill_mode_upper;
    rocsparse_fill_mode lower = rocsparse_fill_mode_lower;
    rocsparse_diag_type unit = rocsparse_diag_type_unit;
    rocsparse_diag_type nonunit = rocsparse_diag_type_non_unit;
    // rocsparse_matrix_type triangular = rocsparse_matrix_type_triangular;
    rocsparse_storage_mode sorted = rocsparse_storage_mode_sorted;
    if(A->prop.uplo == 'L') CHECK(rocsparse_spmat_set_attribute(data->descr_A, rocsparse_spmat_fill_mode, &lower, sizeof(lower)));
    if(A->prop.uplo == 'U') CHECK(rocsparse_spmat_set_attribute(data->descr_A, rocsparse_spmat_fill_mode, &upper, sizeof(upper)));
    if(A->prop.diag == 'U') CHECK(rocsparse_spmat_set_attribute(data->descr_A, rocsparse_spmat_diag_type, &unit, sizeof(unit)));
    if(A->prop.diag == 'N') CHECK(rocsparse_spmat_set_attribute(data->descr_A, rocsparse_spmat_diag_type, &nonunit, sizeof(nonunit)));
    // if(fill != 'N') CHECK(rocsparse_spmat_set_attribute(data->descr_A, rocsparse_spmat_matrix_type, &triangular, sizeof(triangular)));
    CHECK(rocsparse_spmat_set_attribute(data->descr_A, rocsparse_spmat_storage_mode, &sorted, sizeof(sorted)));

    data->op_A = ((A->order == 'R') ? rocsparse_operation_none : rocsparse_operation_transpose);
    data->op_B = ((X->order == 'C') ? rocsparse_operation_none : rocsparse_operation_transpose);

    data->alg = rocsparse_spsm_alg_default;

    T alpha = T{1};

    rocsparse_launch(handle_spblas, q, [&](){
        CHECK(rocsparse_spsm(handle_spblas->h, data->op_A, data->op_B, &alpha, data->descr_A, data->descr_B, data->descr_X, get_rocsparse_data_type<T>(), data->alg, rocsparse_spsm_stage_buffer_size, &data->wss_tmp_spsm, nullptr));
    });

    void * ws_tmp_spsm = ator_tmp_preprocess->alloc(data->wss_tmp_spsm);
    rocsparse_launch(handle_spblas, q, [&](){
        CHECK(rocsparse_spsm(handle_spblas->h, data->op_A, data->op_B, &alpha, data->descr_A, data->descr_B, data->descr_X, get_rocsparse_data_type<T>(), data->alg, rocsparse_spsm_stage_preprocess, &data->wss_tmp_spsm, ws_tmp_spsm));
    });
    ator_tmp_preprocess->free(wss_tmp_spsm);

    wss_tmp_perform = utils::round_up(wss_tmp_spsm, ator_tmp_preprocess->get_align());
#endif
}



template<typename T, typename I>
void w_rocsparse_trsm_dcsx_ddny_ddny<T,I>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    if(A->nrows == 0 || X->ncols == 0) {
        return;
    }

#if HIP_VERSION_MAJOR > 6 || (HIP_VERSION_MAJOR == 6 && HIP_VERSION_MINOR >= 2)
    CHECK(rocsparse_csr_set_pointers(data->descr_A, A->ptrs, A->idxs, A->vals));
    CHECK(rocsparse_dnmat_set_values(data->descr_B, B->vals));
    CHECK(rocsparse_dnmat_set_values(data->descr_X, X->vals));

    // no update of internal matrix structure numerical values needed

    ator_tmp_perform->scope(data->wss_tmp_spsm, [&](void * ws_tmp_spsm){
        // don't ask why the mutex is needed here, I don't know either
        // ./tests/feti_gpu_fuzzing/random.sh lumi 1776951876
        // tried to debug / pinpoint the issue for 3 days and failed. This helped and does not hurt too much.
        // dirichlet gpu splitrhs sparsefactor is problematic. for the above config sometimes fails, for other config fails every time. completely separate workspace for each domain did not help. different rocsparse handle for each domain did not help. for some setting wrong result in 3/64 domains in a single (but different) chunk - always the same domains and same chunks - wrong RHS/X values in same positions every run. But running the whole update again, I get differently wrong values in different places. Singlethreaded works. Single queue works. Chunk size >4 worked. removing or adding other unrelated kernels helped.
        std::lock_guard<std::mutex> lock(global_rocsparse_trsm_perform_mutex);
        rocsparse_launch(handle_spblas, q, [&](){
            T alpha = T{1};
            CHECK(rocsparse_spsm(handle_spblas->h, data->op_A, data->op_B, &alpha, data->descr_A, data->descr_B, data->descr_X, get_rocsparse_data_type<T>(), data->alg, rocsparse_spsm_stage_compute, &data->wss_tmp_spsm, ws_tmp_spsm));
        });
    });
#else
    if(A->order == 'R') CHECK(rocsparse_csr_set_pointers(data->descr_A, A->ptrs, A->idxs, A->vals));
    if(A->order == 'C') CHECK(rocsparse_csc_set_pointers(data->descr_A, A->ptrs, A->idxs, A->vals));
    CHECK(rocsparse_dnmat_set_values(data->descr_B, B->vals));
    CHECK(rocsparse_dnmat_set_values(data->descr_X, X->vals));

    // no update of internal matrix structure numerical values needed

    T alpha = T{1};

    void * ws_tmp_spsm = ator_tmp_perform->alloc(data->wss_tmp_spsm);
    rocsparse_launch(handle_spblas, q, [&](){
        CHECK(rocsparse_spsm(handle_spblas->h, data->op_A, data->op_B, &alpha, data->descr_A, data->descr_B, data->descr_X, get_rocsparse_data_type<T>(), data->alg, rocsparse_spsm_stage_compute, &data->wss_tmp_perform, ws_tmp_spsm));
    });
    ator_tmp_perform->free(ws_tmp_spsm);
#endif


}



#define INSTANTIATE_T_I(T,I) \
template class w_rocsparse_trsm_dcsx_ddny_ddny<T,I>;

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
