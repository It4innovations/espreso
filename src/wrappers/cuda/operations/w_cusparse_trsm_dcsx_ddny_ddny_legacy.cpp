
#ifdef HAVE_CUDA
#ifdef USE_CUSPARSE_LEGACY

#include "wrappers/cuda/operations/w_cusparse_trsm_dcsx_ddny_ddny.h"

#if defined(__GNUC__) && !defined(__clang__)
#define MY_COMPILER_GCC
#elif defined(__clang__)
#define MY_COMPILER_CLANG
#endif

// The legacy cusparse API is deprecated. I know, no need to remind me.
#ifdef MY_COMPILER_GCC
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif
#ifdef MY_COMPILER_CLANG
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
#endif

#include "wrappers/cuda/common_cusparse.h"
#include "wrappers/cuda/common_cuda_mgm.h"



namespace espreso {
namespace gpu {
namespace operations {



struct w_cusparse_trsm_dcsx_ddny_ddny_data
{
    cusparseMatDescr_t descr_A;
    cusparseOperation_t op_A;
    cusparseOperation_t op_X;
    csrsm2Info_t info;
    cusparseSolvePolicy_t policy;
    size_t wss_tmp_csrsm = 0;
    size_t wss_internal = 0;
    Allocator_new * ator_persistent = nullptr;
};



template<typename T, typename I>
w_cusparse_trsm_dcsx_ddny_ddny<T,I>::w_cusparse_trsm_dcsx_ddny_ddny() = default;



template<typename T, typename I>
w_cusparse_trsm_dcsx_ddny_ddny<T,I>::~w_cusparse_trsm_dcsx_ddny_ddny()
{
    if(this->called_preprocess && data) {
        CHECK(cusparseDestroyMatDescr(data->descr_A));
        CHECK(cusparseDestroyCsrsm2Info(data->info));
        data->ator_persistent->fake_free(data->wss_internal);
    }
}



template<typename T, typename I>
char w_cusparse_trsm_dcsx_ddny_ddny<T,I>::internal_get_native_place()
{
    return 'I';
}



template<typename T, typename I>
void w_cusparse_trsm_dcsx_ddny_ddny<T,I>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    if(X->nrows == 0 || X->ncols == 0) {
        wss_tmp_perform = 0;
        return;
    }

    data = std::make_unique<w_cusparse_trsm_dcsx_ddny_ddny_data>();

    data->ator_persistent = ator_persistent;

    CHECK(cusparseCreateCsrsm2Info(&data->info));
    data->policy = CUSPARSE_SOLVE_POLICY_USE_LEVEL;
    data->op_A = ((A->order == 'R') ? CUSPARSE_OPERATION_NON_TRANSPOSE : CUSPARSE_OPERATION_TRANSPOSE);
    data->op_X = ((X->order == 'C') ? CUSPARSE_OPERATION_NON_TRANSPOSE : CUSPARSE_OPERATION_TRANSPOSE);

    auto diag = ((A->prop.diag == 'U') ? CUSPARSE_DIAG_TYPE_UNIT : CUSPARSE_DIAG_TYPE_NON_UNIT);
    auto uplo = (((A->prop.uplo == 'L') == (A->order == 'R')) ? CUSPARSE_FILL_MODE_LOWER : CUSPARSE_FILL_MODE_UPPER);

    CHECK(cusparseCreateMatDescr(&data->descr_A));
    CHECK(cusparseSetMatDiagType(data->descr_A, diag));
    CHECK(cusparseSetMatFillMode(data->descr_A, uplo));
    CHECK(cusparseSetMatIndexBase(data->descr_A, CUSPARSE_INDEX_BASE_ZERO));
    CHECK(cusparseSetMatType(data->descr_A, CUSPARSE_MATRIX_TYPE_GENERAL));

    using U = cpp_to_cuda_type_t<T>;
    U alpha = U{1};

    cusparse_launch(handle_spblas, q, [&](){
        if constexpr(std::is_same_v<T,float>)                CHECK(cusparseScsrsm2_bufferSizeExt(handle_spblas->h, 1, data->op_A, data->op_X, X->nrows, X->ncols, A->nnz, &alpha, data->descr_A, (U*)A->vals, A->ptrs, A->idxs, (U*)X->vals, X->ld, data->info, data->policy, &data->wss_tmp_csrsm));
        if constexpr(std::is_same_v<T,double>)               CHECK(cusparseDcsrsm2_bufferSizeExt(handle_spblas->h, 1, data->op_A, data->op_X, X->nrows, X->ncols, A->nnz, &alpha, data->descr_A, (U*)A->vals, A->ptrs, A->idxs, (U*)X->vals, X->ld, data->info, data->policy, &data->wss_tmp_csrsm));
        if constexpr(std::is_same_v<T,std::complex<float>>)  CHECK(cusparseCcsrsm2_bufferSizeExt(handle_spblas->h, 1, data->op_A, data->op_X, X->nrows, X->ncols, A->nnz, &alpha, data->descr_A, (U*)A->vals, A->ptrs, A->idxs, (U*)X->vals, X->ld, data->info, data->policy, &data->wss_tmp_csrsm));
        if constexpr(std::is_same_v<T,std::complex<double>>) CHECK(cusparseZcsrsm2_bufferSizeExt(handle_spblas->h, 1, data->op_A, data->op_X, X->nrows, X->ncols, A->nnz, &alpha, data->descr_A, (U*)A->vals, A->ptrs, A->idxs, (U*)X->vals, X->ld, data->info, data->policy, &data->wss_tmp_csrsm));
    });

    data->wss_internal = ((data->op_A == CUSPARSE_OPERATION_TRANSPOSE) ? ((8 * A->nnz + 16 * A->nrows)) : (0));
    data->ator_persistent->fake_alloc(data->wss_internal);

    void * ws_tmp_csrsm = ator_tmp_preprocess->alloc(data->wss_tmp_csrsm);
    cusparse_launch(handle_spblas, q, [&](){
        if constexpr(std::is_same_v<T,float>)                CHECK(cusparseScsrsm2_analysis(handle_spblas->h, 1, data->op_A, data->op_X, X->nrows, X->ncols, A->nnz, &alpha, data->descr_A, (U*)A->vals, A->ptrs, A->idxs, (U*)X->vals, X->ld, data->info, data->policy, ws_tmp_csrsm));
        if constexpr(std::is_same_v<T,double>)               CHECK(cusparseDcsrsm2_analysis(handle_spblas->h, 1, data->op_A, data->op_X, X->nrows, X->ncols, A->nnz, &alpha, data->descr_A, (U*)A->vals, A->ptrs, A->idxs, (U*)X->vals, X->ld, data->info, data->policy, ws_tmp_csrsm));
        if constexpr(std::is_same_v<T,std::complex<float>>)  CHECK(cusparseCcsrsm2_analysis(handle_spblas->h, 1, data->op_A, data->op_X, X->nrows, X->ncols, A->nnz, &alpha, data->descr_A, (U*)A->vals, A->ptrs, A->idxs, (U*)X->vals, X->ld, data->info, data->policy, ws_tmp_csrsm));
        if constexpr(std::is_same_v<T,std::complex<double>>) CHECK(cusparseZcsrsm2_analysis(handle_spblas->h, 1, data->op_A, data->op_X, X->nrows, X->ncols, A->nnz, &alpha, data->descr_A, (U*)A->vals, A->ptrs, A->idxs, (U*)X->vals, X->ld, data->info, data->policy, ws_tmp_csrsm));
    });
    ator_tmp_preprocess->free(ws_tmp_csrsm);

    wss_tmp_perform = utils::round_up(data->wss_tmp_csrsm, gpu::mgm::get_natural_pitch_align());
}



template<typename T, typename I>
void w_cusparse_trsm_dcsx_ddny_ddny<T,I>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    if(X->nrows == 0 || X->ncols == 0) {
        return;
    }

    if(place == 'O') {
        gpu::mgm::copy_submit(q, *B, *X);
    }

    using U = cpp_to_cuda_type_t<T>;
    U alpha = U{1};

    void * ws_tmp_csrsm = ator_tmp_perform->alloc(data->wss_tmp_csrsm);
    cusparse_launch(handle_spblas, q, [&](){
        if constexpr(std::is_same_v<T,float>)                CHECK(cusparseScsrsm2_solve(handle_spblas->h, 1, data->op_A, data->op_X, X->nrows, X->ncols, A->nnz, &alpha, data->descr_A, (U*)A->vals, A->ptrs, A->idxs, (U*)X->vals, X->ld, data->info, data->policy, ws_tmp_csrsm));
        if constexpr(std::is_same_v<T,double>)               CHECK(cusparseDcsrsm2_solve(handle_spblas->h, 1, data->op_A, data->op_X, X->nrows, X->ncols, A->nnz, &alpha, data->descr_A, (U*)A->vals, A->ptrs, A->idxs, (U*)X->vals, X->ld, data->info, data->policy, ws_tmp_csrsm));
        if constexpr(std::is_same_v<T,std::complex<float>>)  CHECK(cusparseCcsrsm2_solve(handle_spblas->h, 1, data->op_A, data->op_X, X->nrows, X->ncols, A->nnz, &alpha, data->descr_A, (U*)A->vals, A->ptrs, A->idxs, (U*)X->vals, X->ld, data->info, data->policy, ws_tmp_csrsm));
        if constexpr(std::is_same_v<T,std::complex<double>>) CHECK(cusparseZcsrsm2_solve(handle_spblas->h, 1, data->op_A, data->op_X, X->nrows, X->ncols, A->nnz, &alpha, data->descr_A, (U*)A->vals, A->ptrs, A->idxs, (U*)X->vals, X->ld, data->info, data->policy, ws_tmp_csrsm));
    });
    ator_tmp_perform->free(ws_tmp_csrsm);
}



#define INSTANTIATE_T_I(T,I) \
template class w_cusparse_trsm_dcsx_ddny_ddny<T,I>;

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

#ifdef MY_COMPILER_GCC
#pragma GCC diagnostic pop
#endif
#ifdef MY_COMPILER_CLANG
#pragma clang diagnostic pop
#endif

#endif
#endif
