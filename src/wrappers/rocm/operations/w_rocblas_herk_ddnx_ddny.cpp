
#ifdef HAVE_ROCM

#include "wrappers/rocm/operations/w_rocblas_herk_ddnx_ddny.h"

#include "wrappers/rocm/common_rocblas.h"
#include "wrappers/rocm/common_rocm_mgm.h"
#include "gpu/operations/lincomb_ddnx_ddnx_ddnx.h"



namespace espreso {
namespace gpu {
namespace operations {

// syrk in rocblas overwrites the other triangle, so need to do a workaround
// see https://github.com/ROCm/rocm-libraries/issues/6671



template<typename T>
struct w_rocblas_herk_ddnx_ddny_data
{
    MatrixDenseData_new<T> C_tmp;
    rocblas_fill uplo_C;
    rocblas_operation trans_mode;
    size_t wss_tmp_perform_linear;
    size_t wss_tmp_perform_overlap;
    size_t n;
    size_t k;
    std::unique_ptr<lincomb_ddnx_ddnx_ddnx<T>> op_lincomb;
};



template<typename T>
w_rocblas_herk_ddnx_ddny<T>::w_rocblas_herk_ddnx_ddny() {}



template<typename T>
w_rocblas_herk_ddnx_ddny<T>::~w_rocblas_herk_ddnx_ddny() {}



template<typename T>
void w_rocblas_herk_ddnx_ddny<T>::internal_preprocess_submit(gpu::mgm::queue & q, Allocator_new * /*ator_persistent*/, Allocator_new * /*ator_tmp_preprocess*/)
{
    data = std::make_unique<w_rocblas_herk_ddnx_ddny_data<T>>();

    data->uplo_C = (((C->prop.uplo == 'L') == (C->order == 'C')) ? rocblas_fill_lower : rocblas_fill_upper);
    data->trans_mode = (((mode == math::blas::herk_mode::AAh) == (A->order == 'C')) ? rocblas_operation_none : rocblas_operation_transpose);
    data->n = A->nrows;
    data->k = A->ncols;
    if(mode == math::blas::herk_mode::AhA) {
        std::swap(data->n, data->k);
    }

    data->C_tmp.set(C->nrows, C->ncols, C->order, gpu::mgm::get_natural_pitch_align());
    data->C_tmp.prop = C->prop;
    data->wss_tmp_perform_linear = data->C_tmp.get_memory_impact();

    size_t wss_syrk = rocblas_query(handle_dnblas, q, [&](){
        do_call(q, 'B');
    });
    data->wss_tmp_perform_overlap = std::max(data->wss_tmp_perform_overlap, wss_syrk);

    data->op_lincomb = lincomb_ddnx_ddnx_ddnx<T>::make();
    data->op_lincomb->set_matrix_X(C);
    data->op_lincomb->set_matrix_A(C);
    data->op_lincomb->set_matrix_B(&data->C_tmp);
    data->op_lincomb->set_coefficients(beta, T{1});
    data->op_lincomb->preprocess_submit(q);
    data->wss_tmp_perform_overlap = std::max(data->wss_tmp_perform_overlap, data->op_lincomb->get_wss_tmp_perform());

    wss_tmp_perform = data->wss_tmp_perform_linear + data->wss_tmp_perform_overlap;
}



template<typename T>
void w_rocblas_herk_ddnx_ddny<T>::internal_perform_submit(gpu::mgm::queue & q, AllocatorSinglePointer_new * ator_tmp_perform)
{
    allocators_tmp_perform_scope(ator_tmp_perform, data->wss_tmp_perform_linear, data->wss_tmp_perform_overlap,
      [&](AllocatorArena_new & ator_tmp_perform_linear, AllocatorSinglePointer_new & ator_tmp_perform_overlap){
        data->C_tmp.alloc(&ator_tmp_perform_linear);

        rocblas_launch(handle_dnblas, q, &ator_tmp_perform_overlap, [&](){
            do_call(q, 'C');
        });

        data->op_lincomb->perform_submit(q, &ator_tmp_perform_overlap);

        data->C_tmp.free();
    });
}



template<typename T>
void w_rocblas_herk_ddnx_ddny<T>::do_call(gpu::mgm::queue & q, char stage)
{
    if(utils::is_complex<T>()) eslog::error("complex types not yet supported in herk\n");
    using U = cpp_to_rocblas_type_t<T>;
    U * dummyptr_U = (U*)(sizeof(U));
    U * ptr_A_vals = ((stage == 'B') ? dummyptr_U : (U*)A->vals);
    U * ptr_C_vals = ((stage == 'B') ? dummyptr_U : (U*)data->C_tmp.vals);
    utils::remove_complex_t<T> my_beta = 0;

    if constexpr(std::is_same_v<T,float>)                CHECK(rocblas_ssyrk(handle_dnblas->h, data->uplo_C, data->trans_mode, data->n, data->k, &alpha, ptr_A_vals, A->ld, &my_beta, ptr_C_vals, data->C_tmp.ld));
    if constexpr(std::is_same_v<T,double>)               CHECK(rocblas_dsyrk(handle_dnblas->h, data->uplo_C, data->trans_mode, data->n, data->k, &alpha, ptr_A_vals, A->ld, &my_beta, ptr_C_vals, data->C_tmp.ld));
    if constexpr(std::is_same_v<T,std::complex<float>>)  CHECK(rocblas_cherk(handle_dnblas->h, data->uplo_C, data->trans_mode, data->n, data->k, &alpha, ptr_A_vals, A->ld, &my_beta, ptr_C_vals, data->C_tmp.ld));
    if constexpr(std::is_same_v<T,std::complex<double>>) CHECK(rocblas_zherk(handle_dnblas->h, data->uplo_C, data->trans_mode, data->n, data->k, &alpha, ptr_A_vals, A->ld, &my_beta, ptr_C_vals, data->C_tmp.ld));
}



#define INSTANTIATE_T(T) \
template class w_rocblas_herk_ddnx_ddny<T>;

    #define INSTANTIATE \
    /* INSTANTIATE_T(float) */ \
    INSTANTIATE_T(double) \
    /* INSTANTIATE_T(std::complex<float>) */ \
    INSTANTIATE_T(std::complex<double>)

        INSTANTIATE

    #undef INSTANTIATE
#undef INSTANTIATE_T




}
}
}

#endif
