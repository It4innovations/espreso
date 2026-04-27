
#ifdef HAVE_ROCM

#include "wrappers/rocm/operations/w_rocsparse_gemm_dcsx_ddny_ddnz.h"

#include "wrappers/rocm/common_rocsparse.h"
#include "gpu/operations/lincomb_ddnx_ddnx_ddnx.h"



namespace espreso {
namespace gpu {
namespace operations {



template<typename T, typename I>
struct w_rocsparse_gemm_dcsx_ddny_ddnz_data
{
    rocsparse_spmat_descr descr_A;
    rocsparse_dnmat_descr descr_B;
    rocsparse_dnmat_descr descr_C;
    rocsparse_spmm_alg alg;
};



template<typename T, typename I>
w_rocsparse_gemm_dcsx_ddny_ddnz<T,I>::w_rocsparse_gemm_dcsx_ddny_ddnz() {}



template<typename T, typename I>
w_rocsparse_gemm_dcsx_ddny_ddnz<T,I>::~w_rocsparse_gemm_dcsx_ddny_ddnz()
{
    if(data) {
        CHECK(rocsparse_destroy_spmat_descr(data->descr_A));
        CHECK(rocsparse_destroy_dnmat_descr(data->descr_B));
        CHECK(rocsparse_destroy_dnmat_descr(data->descr_C));
    }
}



template<typename T, typename I>
void w_rocsparse_gemm_dcsx_ddny_ddnz<T,I>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * /*ator_persistent*/, Allocator_new * ator_tmp_preprocess)
{
    if(A->ncols == 0 || A->nrows == 0 || C->ncols == 0) {
        return;
    }

    data = std::make_unique<w_rocsparse_gemm_dcsx_ddny_ddnz_data<T,I>>();

    T * dummyptr_T = (T*)(sizeof(T));
    if(A->order == 'R') CHECK(rocsparse_create_csr_descr(&data->descr_A, A->nrows, A->ncols, A->nnz, A->ptrs, A->idxs, A->vals, get_rocsparse_index_type<I>(), get_rocsparse_index_type<I>(), rocsparse_index_base_zero, get_rocsparse_data_type<T>()));
    if(A->order == 'C') CHECK(rocsparse_create_csc_descr(&data->descr_A, A->nrows, A->ncols, A->nnz, A->ptrs, A->idxs, A->vals, get_rocsparse_index_type<I>(), get_rocsparse_index_type<I>(), rocsparse_index_base_zero, get_rocsparse_data_type<T>()));
    CHECK(rocsparse_create_dnmat_descr(&data->descr_B, B->nrows, B->ncols, B->ld, dummyptr_T, get_rocsparse_data_type<T>(), get_rocsparse_order(B->order)));
    CHECK(rocsparse_create_dnmat_descr(&data->descr_C, C->nrows, C->ncols, C->ld, dummyptr_T, get_rocsparse_data_type<T>(), get_rocsparse_order(C->order)));

    data->alg = rocsparse_spmm_alg_default;

    rocsparse_launch(handle_spblas, q, [&](){
        CHECK(rocsparse_spmm(handle_spblas->h, rocsparse_operation_none, rocsparse_operation_none, &alpha, data->descr_A, data->descr_B, &beta, data->descr_C, get_rocsparse_data_type<T>(), data->alg, rocsparse_spmm_stage_buffer_size, &wss_tmp_perform, nullptr));
    });

    ator_tmp_preprocess->scope(wss_tmp_perform, [&](void * ws_tmp_perform){
        rocsparse_launch(handle_spblas, q, [&](){
            CHECK(rocsparse_spmm(handle_spblas->h, rocsparse_operation_none, rocsparse_operation_none, &alpha, data->descr_A, data->descr_B, &beta, data->descr_C, get_rocsparse_data_type<T>(), data->alg, rocsparse_spmm_stage_preprocess, &wss_tmp_perform, ws_tmp_perform));
        });
    });
}



template<typename T, typename I>
void w_rocsparse_gemm_dcsx_ddny_ddnz<T,I>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    if(A->ncols == 0) {
        lincomb_ddnx_ddnx_ddnx<T>::submit_all(q, C, beta, C, T{0}, nullptr);
        return;
    }
    if(C->nrows == 0 || C->ncols == 0) {
        return;
    }

    if(A->order == 'R') CHECK(rocsparse_csr_set_pointers(data->descr_A, A->ptrs, A->idxs, A->vals));
    if(A->order == 'C') CHECK(rocsparse_csc_set_pointers(data->descr_A, A->ptrs, A->idxs, A->vals));
    CHECK(rocsparse_dnmat_set_values(data->descr_B, B->vals));
    CHECK(rocsparse_dnmat_set_values(data->descr_C, C->vals));

    ator_tmp_perform->scope(wss_tmp_perform, [&](void * ws_tmp_perform){
        rocsparse_launch(handle_spblas, q, [&](){
            CHECK(rocsparse_spmm(handle_spblas->h, rocsparse_operation_none, rocsparse_operation_none, &alpha, data->descr_A, data->descr_B, &beta, data->descr_C, get_rocsparse_data_type<T>(), data->alg, rocsparse_spmm_stage_compute, &wss_tmp_perform, ws_tmp_perform));
        });
    });
}



#define INSTANTIATE_T_I(T,I) \
template class w_rocsparse_gemm_dcsx_ddny_ddnz<T,I>;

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
