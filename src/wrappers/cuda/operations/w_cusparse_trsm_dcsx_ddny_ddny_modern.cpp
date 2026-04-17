
#ifdef HAVE_CUDA
#ifndef USE_CUSPARSE_LEGACY

#include "wrappers/cuda/operations/w_cusparse_trsm_dcsx_ddny_ddny.h"

#include "wrappers/cuda/common_cusparse.h"
#include "wrappers/cuda/common_cuda_mgm.h"



namespace espreso {
namespace gpu {
namespace operations {



struct w_cusparse_trsm_dcsx_ddny_ddny_data
{
    cusparseSpMatDescr_t descr_A;
    cusparseDnMatDescr_t descr_X;
    cusparseDnMatDescr_t descr_B;
    cusparseSpSMDescr_t descr_spsm;
    cusparseOperation_t op_A;
    cusparseOperation_t op_B;
    cusparseSpSMAlg_t spsm_alg;
    Allocator_new * ator_persistent = nullptr;
    void * ws_persistent_spsm = nullptr;
};



template<typename T, typename I>
w_cusparse_trsm_dcsx_ddny_ddny<T,I>::w_cusparse_trsm_dcsx_ddny_ddny()
{
    // cusparseSpSM_updateMatrix does not work
    // Redoing analysis works fine
    // Problems in both splitfactor and splitrhs, though different
    // with splitfactor the result of solve is incorrect
    // with splitrhs it encounters some bad memory access inside the updateMatrix function
    // no time to investigate now ...
    // will investigate more later
    // tested on 2x2x2 subdomains, each 4x4x4 tetra4 elements
    eslog::error("TODO: fix\n");
}



template<typename T, typename I>
w_cusparse_trsm_dcsx_ddny_ddny<T,I>::~w_cusparse_trsm_dcsx_ddny_ddny()
{
    if(this->called_preprocess) {
        data->ator_persistent->free(data->ws_persistent_spsm);

        CHECK(cusparseDestroySpMat(data->descr_A));
        CHECK(cusparseDestroyDnMat(data->descr_X));
        CHECK(cusparseDestroyDnMat(data->descr_B));
        CHECK(cusparseSpSM_destroyDescr(data->descr_spsm));
    }
}



template<typename T, typename I>
char w_cusparse_trsm_dcsx_ddny_ddny<T,I>::internal_get_native_place()
{
    return 'I';
}



template<typename T, typename I>
void w_cusparse_trsm_dcsx_ddny_ddny<T,I>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * /*ator_tmp_preprocess*/)
{
    data = std::make_unique<w_cusparse_trsm_dcsx_ddny_ddny_data>();

    data->ator_persistent = ator_persistent;

    data->op_A = ((A->order == 'R') ? CUSPARSE_OPERATION_NON_TRANSPOSE : CUSPARSE_OPERATION_TRANSPOSE);
    data->op_B = CUSPARSE_OPERATION_NON_TRANSPOSE;
    data->spsm_alg = CUSPARSE_SPSM_ALG_DEFAULT;

    CHECK(cusparseSpSM_createDescr(&data->descr_spsm));

    // only CSR is supported, CSC is not (but CSR+transpose is ok ...) (should be supported in next releases)
    CHECK(cusparseCreateCsr(&data->descr_A, A->nrows, A->ncols, A->nnz, A->ptrs, A->idxs, A->vals, cusparse_index_type<I>(), cusparse_index_type<I>(), CUSPARSE_INDEX_BASE_ZERO, cusparse_data_type<T>()));
    auto nonunit = CUSPARSE_DIAG_TYPE_NON_UNIT;
    auto lower = CUSPARSE_FILL_MODE_LOWER;
    auto upper = CUSPARSE_FILL_MODE_UPPER;
    CHECK(cusparseSpMatSetAttribute(data->descr_A, CUSPARSE_SPMAT_DIAG_TYPE, &nonunit, sizeof(nonunit)));
    if((A->prop.uplo == 'L') == (A->order == 'R')) CHECK(cusparseSpMatSetAttribute(data->descr_A, CUSPARSE_SPMAT_FILL_MODE, &lower, sizeof(lower)));
    if((A->prop.uplo == 'U') == (A->order == 'R')) CHECK(cusparseSpMatSetAttribute(data->descr_A, CUSPARSE_SPMAT_FILL_MODE, &upper, sizeof(upper)));

    T * dummyptr_T = (T*)(sizeof(T));
    CHECK(cusparseCreateDnMat(&data->descr_X, X->nrows, X->ncols, X->ld, dummyptr_T, cusparse_data_type<T>(), cusparse_order(X->order)));
    CHECK(cusparseCreateDnMat(&data->descr_B, B->nrows, B->ncols, B->ld, dummyptr_T, cusparse_data_type<T>(), cusparse_order(B->order)));

    T alpha = T{1};

    size_t wss_persistent_spsm = 0;
    cusparse_launch(handle_spblas, q, [&](){
        CHECK(cusparseSpSM_bufferSize(handle_spblas->h, data->op_A, data->op_B, &alpha, data->descr_A, data->descr_B, data->descr_X, cusparse_data_type<T>(), data->spsm_alg, data->descr_spsm, &wss_persistent_spsm));
    });

    data->ws_persistent_spsm = data->ator_persistent->alloc(wss_persistent_spsm);

    cusparse_launch(handle_spblas, q, [&](){
        CHECK(cusparseSpSM_analysis(handle_spblas->h, data->op_A, data->op_B, &alpha, data->descr_A, data->descr_B, data->descr_X, cusparse_data_type<T>(), data->spsm_alg, data->descr_spsm, data->ws_persistent_spsm));
    });

    wss_tmp_perform = 0;
}



template<typename T, typename I>
void w_cusparse_trsm_dcsx_ddny_ddny<T,I>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * /*ator_tmp_perform*/)
{
    if(B->nrows == 0 || B->ncols == 0 || X->nrows == 0 || X->ncols == 0) {
        return;
    }

    CHECK(cusparseCsrSetPointers(data->descr_A, A->ptrs, A->idxs, A->vals));
    CHECK(cusparseDnMatSetValues(data->descr_X, X->vals));
    CHECK(cusparseDnMatSetValues(data->descr_B, B->vals));

    T alpha = T{1};

    // my protocol forces me to "notice" that matrix values have changed
    #if CUDART_VERSION >= 12040
        cusparse_launch(handle_spblas, q, [&](){
            CHECK(cusparseSpSM_updateMatrix(handle_spblas->h, data->descr_spsm, A->vals, CUSPARSE_SPSM_UPDATE_GENERAL));
        });
    #else
        cusparse_launch(handle_spblas, q, [&](){
            CHECK(cusparseSpSM_analysis(handle_spblas->h, data->op_A, data->op_B, &alpha, data->descr_A, data->descr_B, data->descr_X, cusparse_data_type<T>(), data->spsm_alg, data->descr_spsm, data->ws_persistent_spsm));
        });
    #endif

    cusparse_launch(handle_spblas, q, [&](){
        CHECK(cusparseSpSM_solve(handle_spblas->h, data->op_A, data->op_B, &alpha, data->descr_A, data->descr_B, data->descr_X, cusparse_data_type<T>(), data->spsm_alg, data->descr_spsm));
    });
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

#endif
#endif
