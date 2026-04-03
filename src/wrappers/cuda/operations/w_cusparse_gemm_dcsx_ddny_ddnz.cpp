
#ifdef HAVE_CUDA

#include "wrappers/cuda/operations/w_cusparse_gemm_dcsx_ddny_ddnz.h"

#include "wrappers/cuda/common_cusparse.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
struct w_cusparse_gemm_dcsx_ddny_ddnz_data
{
    cusparseSpMatDescr_t descr_A;
    cusparseDnMatDescr_t descr_B;
    cusparseDnMatDescr_t descr_C;
    cusparseOperation_t op_A;
    cusparseOperation_t op_B;
    cusparseSpMMAlg_t spmm_alg;
    Allocator_new * ator_persistent;
    void * ws_persistent_spmm = nullptr;
    std::unique_ptr<gemm_dcsx_ddny_ddnz<T,I>> op_gemm_bugfix;
    MatrixDenseView_new<T> tmp_mat_bugfix;
};



template<typename T, typename I>
w_cusparse_gemm_dcsx_ddny_ddnz<T,I>::w_cusparse_gemm_dcsx_ddny_ddnz() = default;



template<typename T, typename I>
w_cusparse_gemm_dcsx_ddny_ddnz<T,I>::~w_cusparse_gemm_dcsx_ddny_ddnz()
{
    if(this->called_preprocess) {
        data->ator_persistent->free(data->ws_persistent_spmm);

        CHECK(cusparseDestroySpMat(data->descr_A));
        CHECK(cusparseDestroyDnMat(data->descr_B));
        CHECK(cusparseDestroyDnMat(data->descr_C));
    }
}



template<typename T, typename I>
void w_cusparse_gemm_dcsx_ddny_ddnz<T,I>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * ator_persistent, Allocator_new * ator_tmp_preprocess)
{
    data = std::make_unique<w_cusparse_gemm_dcsx_ddny_ddnz_data<T,I>>();

    data->ator_persistent = ator_persistent;

    if(C->nrows == 0 || C->ncols == 0) {
        return;
    }
    if(handle_spblas->version < 12600 && B->nrows == 0) {
        // if k == 0, matrix C is not scaled
        // https://docs.nvidia.com/cuda/archive/12.9.1/cuda-toolkit-release-notes/index.html#cusparse-release-12-5-update-1
        // fixed in 12.5.1, but lets round it up to 12.6 to make the version comparison easier
        if(beta == T{1.0}) {
            // no issue here
            return;
        }
        eslog::error("w_cusparse_gemm_dcsx_ddny_ddnz: buggy cuSPARSE, TODO fix\n");
    }
    if(handle_spblas->version < 12600 && B->order == 'R' && B->ncols == 1 && B->ld != 1) {
        data->tmp_mat_bugfix.set_view(B->nrows, B->ncols, 1, B->order, nullptr, AllocatorDummy_new::get_singleton(false,true));
        data->op_gemm_bugfix = gemm_dcsx_ddny_ddnz<T,I>::make();
        data->op_gemm_bugfix->set_handles(handle_spblas);
        data->op_gemm_bugfix->set_matrix_A(A);
        data->op_gemm_bugfix->set_matrix_B(&data->tmp_mat_bugfix);
        data->op_gemm_bugfix->set_matrix_C(C);
        data->op_gemm_bugfix->set_coefficients(alpha, beta);
        data->op_gemm_bugfix->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        wss_tmp_perform = 0;
        wss_tmp_perform += utils::round_up(B->nrows * sizeof(T), gpu::mgm::get_natural_pitch_align());
        wss_tmp_perform += data->op_gemm_bugfix->get_wss_tmp_perform();
        return;
    }
    if(handle_spblas->version < 12600 && C->order == 'R' && C->ncols == 1 && C->ld != 1) {
        // if n==1 and rowmajor C and C has only a single column
        //   SpMV is probably called internally, and it ignores LD of matrix C (assumes ld=ncols=1), so wrong result
        // not documented, but tested that it was fixed between 12.4 and 12.6
        // fix: copy C into a ld=1 rowmajor matrix and use that in gemv, then copy result back
        // same with matrix B
        data->tmp_mat_bugfix.set_view(C->nrows, C->ncols, 1, C->order, nullptr, AllocatorDummy_new::get_singleton(false,true));
        data->op_gemm_bugfix = gemm_dcsx_ddny_ddnz<T,I>::make();
        data->op_gemm_bugfix->set_handles(handle_spblas);
        data->op_gemm_bugfix->set_matrix_A(A);
        data->op_gemm_bugfix->set_matrix_B(B);
        data->op_gemm_bugfix->set_matrix_C(&data->tmp_mat_bugfix);
        data->op_gemm_bugfix->set_coefficients(alpha, beta);
        data->op_gemm_bugfix->preprocess_submit(q, ator_persistent, ator_tmp_preprocess);
        wss_tmp_perform = 0;
        wss_tmp_perform += utils::round_up(C->nrows * sizeof(T), gpu::mgm::get_natural_pitch_align());
        wss_tmp_perform += data->op_gemm_bugfix->get_wss_tmp_perform();
        return;
    }

    data->op_A = CUSPARSE_OPERATION_NON_TRANSPOSE;
    data->op_B = CUSPARSE_OPERATION_NON_TRANSPOSE;
    data->spmm_alg = CUSPARSE_SPMM_ALG_DEFAULT;

    T * dummyptr_T = (T*)(sizeof(T));
    if(A->order == 'R') CHECK(cusparseCreateCsr(&data->descr_A, A->nrows, A->ncols, A->nnz, A->ptrs, A->idxs, A->vals, cusparse_index_type<I>(), cusparse_index_type<I>(), CUSPARSE_INDEX_BASE_ZERO, cusparse_data_type<T>()));
    if(A->order == 'C') CHECK(cusparseCreateCsc(&data->descr_A, A->nrows, A->ncols, A->nnz, A->ptrs, A->idxs, A->vals, cusparse_index_type<I>(), cusparse_index_type<I>(), CUSPARSE_INDEX_BASE_ZERO, cusparse_data_type<T>()));
    CHECK(cusparseCreateDnMat(&data->descr_B, B->nrows, B->ncols, B->ld, dummyptr_T, cusparse_data_type<T>(), cusparse_order(B->order)));
    CHECK(cusparseCreateDnMat(&data->descr_C, C->nrows, C->ncols, C->ld, dummyptr_T, cusparse_data_type<T>(), cusparse_order(C->order)));

    // sometimes, with cuda<12.6, for n=1 k=1 and maybe k=2, the buffersize is not set and is left at the original value, uninitialized
    // so set it to some default hopefully reasonable value
    size_t wss_persistent_spmm = 1024;
    cusparse_launch(handle_spblas, q, [&](){
        CHECK(cusparseSpMM_bufferSize(handle_spblas->h, data->op_A, data->op_B, &alpha, data->descr_A, data->descr_B, &beta, data->descr_C, cusparse_data_type<T>(), data->spmm_alg, &wss_persistent_spmm));
    });

    data->ws_persistent_spmm = data->ator_persistent->alloc(wss_persistent_spmm);

    cusparse_launch(handle_spblas, q, [&](){
        CHECK(cusparseSpMM_preprocess(handle_spblas->h, data->op_A, data->op_B, &alpha, data->descr_A, data->descr_B, &beta, data->descr_C, cusparse_data_type<T>(), data->spmm_alg, data->ws_persistent_spmm));
    });

    wss_tmp_perform = 0;
}



template<typename T, typename I>
void w_cusparse_gemm_dcsx_ddny_ddnz<T,I>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    if(C->nrows == 0 || C->ncols == 0) {
        return;
    }
    if(handle_spblas->version < 12600 && B->nrows == 0) {
        if(beta == T{1.0}) {
            // no issue here
            return;
        }
        eslog::error("w_cusparse_gemm_dcsx_ddny_ddnz: buggy cuSPARSE, TODO fix\n");
        // TODO: just scale the matrix C by beta if beta != 1
    }
    if(handle_spblas->version < 12600 && B->order == 'R' && B->ncols == 1 && B->ld != 1) {
        AllocatorArena_new ator_arena(ator_tmp_perform, ator_tmp_perform->get_pointer(), ator_tmp_perform->get_capacity());

        data->tmp_mat_bugfix.vals = ((Allocator_new*)&ator_arena)->alloc<T>(B->nrows);
        gpu::mgm::copy_submit(q, *B, data->tmp_mat_bugfix);

        AllocatorSinglePointer_new::alloc_from_with_scope(&ator_arena, data->op_gemm_bugfix->get_wss_tmp_perform(), [&](AllocatorSinglePointer_new & ator_tmp_2){
            data->op_gemm_bugfix->perform_submit(q, &ator_tmp_2);
        });

        ((Allocator_new*)&ator_arena)->free(data->tmp_mat_bugfix.vals);

        return;
    }
    if(handle_spblas->version < 12600 && C->order == 'R' && C->ncols == 1 && C->ld != 1) {
        AllocatorArena_new ator_arena(ator_tmp_perform, ator_tmp_perform->get_pointer(), ator_tmp_perform->get_capacity());

        data->tmp_mat_bugfix.vals = ((Allocator_new*)&ator_arena)->alloc<T>(C->nrows);
        gpu::mgm::copy_submit(q, *C, data->tmp_mat_bugfix);

        AllocatorSinglePointer_new::alloc_from_with_scope(&ator_arena, data->op_gemm_bugfix->get_wss_tmp_perform(), [&](AllocatorSinglePointer_new & ator_tmp_2){
            data->op_gemm_bugfix->perform_submit(q, &ator_tmp_2);
        });

        gpu::mgm::copy_submit(q, data->tmp_mat_bugfix, *C);
        ((Allocator_new*)&ator_arena)->free(data->tmp_mat_bugfix.vals);

        return;
    }

    if(A->order == 'R') CHECK(cusparseCsrSetPointers(data->descr_A, A->ptrs, A->idxs, A->vals));
    if(A->order == 'C') CHECK(cusparseCscSetPointers(data->descr_A, A->ptrs, A->idxs, A->vals));
    CHECK(cusparseDnMatSetValues(data->descr_B, utils::replace_if_nullptr(B->vals)));
    CHECK(cusparseDnMatSetValues(data->descr_C, C->vals));

    cusparse_launch(handle_spblas, q, [&](){
        CHECK(cusparseSpMM(handle_spblas->h, data->op_A, data->op_B, &alpha, data->descr_A, data->descr_B, &beta, data->descr_C, cusparse_data_type<T>(), data->spmm_alg, data->ws_persistent_spmm));
    });
}



#define INSTANTIATE_T_I(T,I) \
template class w_cusparse_gemm_dcsx_ddny_ddnz<T,I>;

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
