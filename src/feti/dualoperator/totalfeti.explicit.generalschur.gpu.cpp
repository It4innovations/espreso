
#include "feti/dualoperator/totalfeti.explicit.generalschur.gpu.h"

#include "math/operations/submatrix_dnx_dnx_noncontig.h"
#include "math/operations/supermatrix_dnx_dnx_noncontig.h"
#include "math/operations/fill_dnx.h"
#include "feti/common/applyB.h"
#include "basis/utilities/minmaxavg.h"
#include "basis/utilities/stacktimer.h"
#include "esinfo/meshinfo.h"
#include "gpu/gpu_kernels.h"

#include <algorithm>



namespace espreso {



template<typename T, typename I>
TotalFETIExplicitGeneralSchurGpu<T,I>::TotalFETIExplicitGeneralSchurGpu(FETI<T> &feti) : DualOperator<T>(feti)
    , main_q(feti.gpu.main_q)
    , queues(feti.gpu.queues)
    , handles_dnblas(feti.gpu.handles_dnblas)
    , handles_spblas(feti.gpu.handles_spblas)
{
    setup_config(cfg, feti.configuration);
}



template<typename T, typename I>
TotalFETIExplicitGeneralSchurGpu<T,I>::~TotalFETIExplicitGeneralSchurGpu()
{
    if(feti.configuration.gpu_use_graph && called_update) {
        for(auto & data : domain_data) {
            gpu::mgm::graph_destroy(data.op_sc_graph);
        }
    }
}



template<typename T, typename I>
void TotalFETIExplicitGeneralSchurGpu<T,I>::info()
{
    eslog::info(" = EXPLICIT TOTAL FETI OPERATOR USING GENERAL SCHUR ON GPU                                   = \n");

    if(cfg.print_config) {
        auto order_to_string = [](char order){ switch(order){ case 'R': return "ROW_MAJOR"; case 'C': return "COL_MAJOR"; default: return "UNDEFINED"; }};
        auto bool_to_string = [](bool val){ return val ? "TRUE" : "FALSE";};
        auto loop_split_to_string = [](char val){ switch(val){ case 'C': return "COMBINED"; case 'S': return "SEPARATE"; default: return "UNDEFINED"; }};
        auto schur_impl_to_string = [](schur_impl_t schur_impl){ switch(schur_impl) { case schur_impl_t::autoselect: return "autoselect"; case schur_impl_t::manual_simple: return "manual_simple"; case schur_impl_t::triangular: return "triangular"; default: return "UNDEFINED"; } };
        auto schur_impl_to_string_actual = [](schur_impl_t schur_impl){ return gpu::operations::schur_hcsx_ddny<T,I>::make(schur_impl)->get_name(); };

        eslog::info(" =   %-50s       %+30s = \n", "mainloop_update_split", loop_split_to_string(cfg.mainloop_update_split));
        eslog::info(" =   %-50s       %+30s = \n", "synchronize_after_update_mainloops", bool_to_string(cfg.gpu_wait_after_mainloop_update));
        eslog::info(" =   %-50s       %+30s = \n", "inner_timers", bool_to_string(cfg.inner_timers));
        eslog::info(" =   %-50s       %+30s = \n", "outer_timers", bool_to_string(cfg.outer_timers));
        eslog::info(" =   %-50s       %+30s = \n", "order_F", order_to_string(cfg.order_F));
        eslog::info(" =   %-50s       %+30s = \n", "schur implementation", schur_impl_to_string(cfg.schur_impl));
        eslog::info(" =   %-50s       %+30s = \n", "schur implementation actual", schur_impl_to_string_actual(cfg.schur_impl));
    }

    eslog::info(minmaxavg<size_t>::compute_from_allranks(domain_data.begin(), domain_data.end(), [](const per_domain_stuff & data){ return data.n_dofs_domain; }).to_string("  Domain volume [dofs]").c_str());
    eslog::info(minmaxavg<size_t>::compute_from_allranks(domain_data.begin(), domain_data.end(), [](const per_domain_stuff & data){ return data.n_dofs_interface; }).to_string("  Domain interface [dofs]").c_str());
    eslog::info(" = ----------------------------------------------------------------------------------------- = \n");
}



template<typename T, typename I>
void TotalFETIExplicitGeneralSchurGpu<T,I>::set(const step::Step &step)
{
    if(cfg.outer_timers) stacktimer::enable();
    stacktimer::push("TotalFETIExplicitGeneralSchurGpu::set");

    n_domains = feti.K.size();

    domain_data.resize(n_domains);
    
    for(size_t di = 0; di < n_domains; di++) {
        per_domain_stuff & data = domain_data[di];
        data.n_dofs_domain = feti.B1[di].ncols;
        data.n_dofs_interface = feti.B1[di].nrows;
    }

    d_Fs_allocated.resize((n_domains - 1) / 2 + 1);
    {
        std::vector<size_t> domain_idxs_sorted_by_f_size_desc(n_domains);
        for(size_t di = 0; di < n_domains; di++) {
            domain_idxs_sorted_by_f_size_desc[di] = di;
        }
        std::sort(domain_idxs_sorted_by_f_size_desc.rbegin(), domain_idxs_sorted_by_f_size_desc.rend(), [&](size_t dl, size_t dr){ return domain_data[dl].n_dofs_interface < domain_data[dr].n_dofs_interface; });
        for(size_t i = 0; i < n_domains; i++) {
            size_t di = domain_idxs_sorted_by_f_size_desc[i];
            size_t qi = i % feti.gpu.n_queues;
            size_t di_bigger = domain_idxs_sorted_by_f_size_desc[(i / 2) * 2];
            size_t allocated_F_index = i / 2;
            MatrixDenseData_new<T> & d_F_allocd = d_Fs_allocated[allocated_F_index];
            per_domain_stuff & data_bigger = domain_data[di_bigger];
            per_domain_stuff & data_di = domain_data[di];
            if(di == di_bigger) {
                d_F_allocd.set_and_alloc(data_bigger.n_dofs_interface + (cfg.order_F == 'R'), data_bigger.n_dofs_interface + (cfg.order_F == 'C'), cfg.order_F, feti.gpu.ators_persistent[qi].get());
            }
            if(di == di_bigger) {
                data_di.d_F = d_F_allocd.get_submatrix_view(0, data_di.n_dofs_interface, 0, data_di.n_dofs_interface);
                data_di.d_F.prop.uplo = (d_F_allocd.order == 'R') ? 'U' : 'L';
            } else {
                data_di.d_F = d_F_allocd.get_submatrix_view((int)(cfg.order_F == 'R'), data_di.n_dofs_interface + (int)(cfg.order_F == 'R'), (int)(cfg.order_F == 'C'), data_di.n_dofs_interface + (int)(cfg.order_F == 'C'));
                data_di.d_F.prop.uplo = (d_F_allocd.order == 'R') ? 'L' : 'U';
            }
            data_di.d_F.prop.symm = MatrixSymmetry_new::hermitian;
        }
    }

    {
        std::vector<MatrixDenseView_new<T>*> Fs_vector(n_domains);
        for(size_t di = 0; di < n_domains; di++) {
            Fs_vector[di] = &domain_data[di].d_F;
        }

        applicator.set_config(cfg.apply_wait_intermediate, cfg.inner_timers);
        applicator.set_feti(&feti);
        applicator.set_memory('C', 'G');
        applicator.set_D2C_map(&feti.D2C);
        applicator.set_Fs(Fs_vector);
        applicator.set_apply_target(cfg.apply_where);
        applicator.preprocess();
    }

    stacktimer::push("TotalFETIExplicitGeneralSchurGpu::set preprocess");
    if(!cfg.inner_timers) stacktimer::disable();
    feti.gpu.glag_resource->begin_usage();
    #pragma omp parallel for schedule(static,1)
    for(size_t di = 0; di < n_domains; di++) {
        size_t qi = di % feti.gpu.n_queues;
        per_domain_stuff & data = domain_data[di];

        stacktimer::info("preprocess subdomain %zu", di);

        math::combine(data.Kreg_old, feti.K[di], feti.RegMat[di]);
        if constexpr(utils::is_real<T>())    data.Kreg_old.type = Matrix_Type::REAL_SYMMETRIC_POSITIVE_DEFINITE;
        if constexpr(utils::is_complex<T>()) data.Kreg_old.type = Matrix_Type::COMPLEX_HERMITIAN_POSITIVE_DEFINITE;
        data.Kreg_old.shape = feti.K[di].shape;

        data.Bt = MatrixCsxView_new<T,I>::from_old(feti.B1[di]).get_transposed_reordered_view();
        data.Kreg = MatrixCsxView_new<T,I>::from_old(data.Kreg_old);

        AllocatorGLAGtemporary_new ator_tmp_glag(*feti.gpu.glag_resource, qi);
    
        data.op_sc = gpu::operations::schur_hcsx_ddny<T,I>::make(cfg.schur_impl);
        data.op_sc->set_handles(handles_spblas[qi], handles_dnblas[qi]);
        data.op_sc->set_coefficients(-1);
        data.op_sc->set_matrix(&data.Kreg, &data.Bt, nullptr, nullptr);
        data.op_sc->set_sc(&data.d_F);
        data.op_sc->set_need_solve_A11(true);
        data.op_sc->preprocess_submit(queues[qi], feti.gpu.ators_persistent[qi].get(), &ator_tmp_glag);

        if(feti.configuration.gpu_use_graph && (gpu::mgm::get_implementation() != gpu::mgm::gpu_wrapper_impl::ROCM)) {
            AllocatorSinglePointer_new::alloc_from_with_scope(&ator_tmp_glag, data.op_sc->get_wss_tmp_perform(), [&](AllocatorSinglePointer_new & ator){
                data.op_sc_graph = gpu::mgm::graph_create_capture([&](gpu::mgm::queue & q_tmp){
                    data.op_sc->perform_3_submit(q_tmp, &ator);
                });
            });
        }
    }
    if(!cfg.inner_timers) stacktimer::enable();
    if(feti.configuration.gpu_use_graph && (gpu::mgm::get_implementation() == gpu::mgm::gpu_wrapper_impl::ROCM)) {
        // HIP/ROCm has issues with capturing and hipFreeAsync and hipHostMalloc
        // so I cannot mix capture with preprocess (because hipHostMalloc) and cannot run in parallel (because hipFreeAsync from another domain's glag)
        // the tmp workspace pointer does not matter here, it should only be a properly allocated device pointer
        stacktimer::push("graph capture special for ROCm");
        size_t max_wss_tmp_perform = utils::transform_max(domain_data.begin(), domain_data.end(), [](auto & data){ return data.op_sc->get_wss_tmp_perform(); });
        void * tmp_ptr = feti.gpu.glag_resource->alloc_temporary(0, max_wss_tmp_perform);
        if(!cfg.inner_timers) stacktimer::disable();
        #pragma omp parallel for schedule(static,1)
        for(size_t di = 0; di < n_domains; di++) {
            per_domain_stuff & data = domain_data[di];
            AllocatorSinglePointer_new ator_tmp(AllocatorGPU_new::get_singleton(), tmp_ptr, max_wss_tmp_perform);
            data.op_sc_graph = gpu::mgm::graph_create_capture([&](gpu::mgm::queue & q_tmp){
                data.op_sc->perform_3_submit(q_tmp, &ator_tmp);
            });
        }
        if(!cfg.inner_timers) stacktimer::enable();
        stacktimer::pop();
        feti.gpu.glag_resource->free_temporary(0, tmp_ptr);
    }
    feti.gpu.glag_resource->end_usage();
    gpu::mgm::device_wait();
    stacktimer::pop();

    // clean up the mess from buggy openmp in clang
    utils::run_dummy_parallel_region();

    stacktimer::pop();
    if(cfg.outer_timers) stacktimer::disable();
}



template<typename T, typename I>
void TotalFETIExplicitGeneralSchurGpu<T,I>::update(const step::Step &step)
{
    if(cfg.outer_timers) stacktimer::enable();
    stacktimer::push("TotalFETIExplicitGeneralSchurGpu::update");

    if(!called_update) {
        n_queues_update = feti.gpu_helper_reserve_tmp_memory(ators_tmp, [&](size_t di){
            return domain_data[di].op_sc->get_wss_tmp_perform();
        });
        queue_mutexes = std::vector<std::mutex>(n_queues_update);
    }

    stacktimer::push("update_mainloop");
    if(cfg.mainloop_update_split == 'C') {
        stacktimer::push("update_mainloop_combined");
        if(!cfg.inner_timers) stacktimer::disable();
        #pragma omp parallel for schedule(static,1)
        for(size_t di = 0; di < n_domains; di++) {
            per_domain_stuff & data = domain_data[di];
            size_t qi = di % n_queues_update;

            math::sumCombined(data.Kreg_old, T{1.0}, feti.K[di], feti.RegMat[di]);

            data.op_sc->perform_1();
            data.op_sc->perform_2();
            {
                std::unique_lock<std::mutex> lock(queue_mutexes[qi]);
                if(feti.configuration.gpu_use_graph) {
                    if(!called_update) {
                        graph_update_recapture(data.op_sc_graph, [&](gpu::mgm::queue & q_tmp){
                            data.op_sc->perform_3_submit(q_tmp, &ators_tmp[qi]);
                        });
                    }
                    gpu::mgm::graph_submit(queues[qi], data.op_sc_graph);
                } else {
                    data.op_sc->perform_3_submit(queues[qi], &ators_tmp[qi]);
                }
            }

            applicator.update_F(di, qi);
        };
        if(!cfg.inner_timers) stacktimer::enable();
        stacktimer::pop();

        // clean up the mess from buggy openmp in clang
        utils::run_dummy_parallel_region();

        if(cfg.gpu_wait_after_mainloop_update) {
            stacktimer::push("update_wait_to_finish_after_mainloop");
            gpu::mgm::device_wait();
            stacktimer::pop();
        }
    }
    if(cfg.mainloop_update_split == 'S') {
        stacktimer::push("update_mainloop_separate_1");
        if(!cfg.inner_timers) stacktimer::disable();
        #pragma omp parallel for schedule(static,1)
        for(size_t di = 0; di < n_domains; di++) {
            per_domain_stuff & data = domain_data[di];

            math::sumCombined(data.Kreg_old, T{1.0}, feti.K[di], feti.RegMat[di]);

            data.op_sc->perform_1();
        }
        if(!cfg.inner_timers) stacktimer::enable();
        stacktimer::pop();

        // clean up the mess from buggy openmp in clang
        utils::run_dummy_parallel_region();

        stacktimer::push("update_mainloop_separate_2");
        if(!cfg.inner_timers) stacktimer::disable();
        #pragma omp parallel for schedule(static,1)
        for(size_t di = 0; di < n_domains; di++) {
            per_domain_stuff & data = domain_data[di];

            data.op_sc->perform_2();
        }
        if(!cfg.inner_timers) stacktimer::enable();
        stacktimer::pop();

        stacktimer::push("update_mainloop_separate_3");
        stacktimer::push("update_mainloop_separate_3_submit");
        if(!cfg.inner_timers) stacktimer::disable();
        #pragma omp parallel for schedule(static,1)
        for(size_t di = 0; di < n_domains; di++) {
            per_domain_stuff & data = domain_data[di];
            size_t qi = di % n_queues_update;

            {
                std::unique_lock<std::mutex> lock(queue_mutexes[qi]);
                if(feti.configuration.gpu_use_graph) {
                    if(!called_update) {
                        graph_update_recapture(data.op_sc_graph, [&](gpu::mgm::queue & q_tmp){
                            data.op_sc->perform_3_submit(q_tmp, &ators_tmp[qi]);
                        });
                    }
                    gpu::mgm::graph_submit(queues[qi], data.op_sc_graph);
                } else {
                    data.op_sc->perform_3_submit(queues[qi], &ators_tmp[qi]);
                }
            }

            applicator.update_F(di, qi);
        }
        if(!cfg.inner_timers) stacktimer::enable();
        stacktimer::pop();

        if(cfg.gpu_wait_after_mainloop_update) {
            stacktimer::push("update_mainloop_separate_3_wait");
            gpu::mgm::device_wait();
            stacktimer::pop();
        }
        stacktimer::pop();
    }
    stacktimer::pop();

    // clean up the mess from buggy openmp in clang
    utils::run_dummy_parallel_region();

    stacktimer::push("update_second_part");
    {
        stacktimer::push("update_compute_vector_d");
        if(!cfg.inner_timers) stacktimer::disable();
        {
            if (feti.updated.B) {
                d.resize();
            }
            std::vector<Vector_Dense<T,I>> Kplus_fs(n_domains);
            #pragma omp parallel for schedule(static,1)
            for(size_t di = 0; di < n_domains; di++) {
                Kplus_fs[di].resize(feti.f[di].size);
                VectorDenseView_new<T> f_new = VectorDenseView_new<T>::from_old(feti.f[di]);
                VectorDenseView_new<T> Kplus_f_new = VectorDenseView_new<T>::from_old(Kplus_fs[di]);
                domain_data[di].op_sc->solve_A11(f_new, Kplus_f_new);
            }
            applyB(feti, Kplus_fs, d);
            d.synchronize();
            math::add(d, T{-1}, feti.c);
        }
        if(!cfg.inner_timers) stacktimer::enable();
        stacktimer::pop();
    }
    stacktimer::pop();

    stacktimer::push("update_final_wait");
    gpu::mgm::device_wait();
    stacktimer::pop();

    called_update = true;

    stacktimer::pop();
    if(cfg.outer_timers) stacktimer::disable();
}



template<typename T, typename I>
void TotalFETIExplicitGeneralSchurGpu<T,I>::apply(const Vector_Dual<T> &x_cluster, Vector_Dual<T> &y_cluster)
{
    if(cfg.outer_timers) stacktimer::enable();
    stacktimer::push("TotalFETIExplicitGeneralSchurGpu::apply (vector)");

    VectorDenseView_new<T> x_cluster_new = VectorDenseView_new<T>::from_old(x_cluster);
    VectorDenseView_new<T> y_cluster_new = VectorDenseView_new<T>::from_old(y_cluster);

    applicator.apply(x_cluster_new, y_cluster_new);

    stacktimer::push("dual_synchronize");
    y_cluster.synchronize();
    stacktimer::pop();

    stacktimer::pop();
    if(cfg.outer_timers) stacktimer::disable();
}



template<typename T, typename I>
void TotalFETIExplicitGeneralSchurGpu<T,I>::apply(const Matrix_Dual<T> &X_cluster, Matrix_Dual<T> &Y_cluster)
{
    if(cfg.outer_timers) stacktimer::enable();
    stacktimer::push("TotalFETIExplicitGeneralSchurGpu::apply (matrix)");

    MatrixDenseView_new<T> X_cluster_new = MatrixDenseView_new<T>::from_old(X_cluster).get_transposed_reordered_view();
    MatrixDenseView_new<T> Y_cluster_new = MatrixDenseView_new<T>::from_old(Y_cluster).get_transposed_reordered_view();

    applicator.apply(X_cluster_new, Y_cluster_new);
    
    stacktimer::push("dual_synchronize");
    Y_cluster.synchronize();
    stacktimer::pop();

    stacktimer::pop();
    if(cfg.outer_timers) stacktimer::disable();
}



template<typename T, typename I>
void TotalFETIExplicitGeneralSchurGpu<T,I>::apply(const Matrix_Dual<T> &X_cluster, Matrix_Dual<T> &Y_cluster, const std::vector<int> &filter)
{
    if(cfg.outer_timers) stacktimer::enable();
    stacktimer::push("TotalFETIExplicitGeneralSchurGpu::apply (matrix,filter)");

    std::vector<I> filtered_idxs;
    for(size_t i = 0; i < filter.size(); i++) {
        if(filter[i]) {
            filtered_idxs.push_back(i);
        }
    }
    VectorDenseView_new<I> filter_map;
    filter_map.set_view(filtered_idxs.size(), filtered_idxs.data());

    MatrixDenseView_new<T> X_cluster_new = MatrixDenseView_new<T>::from_old(X_cluster).get_transposed_reordered_view();
    MatrixDenseView_new<T> Y_cluster_new = MatrixDenseView_new<T>::from_old(Y_cluster).get_transposed_reordered_view();

    MatrixDenseData_new<T> X_cluster_filtered;
    X_cluster_filtered.set_and_alloc(X_cluster_new.ncols, filter_map.size, X_cluster_new.order, AllocatorCPU_new::get_singleton());

    MatrixDenseData_new<T> Y_cluster_filtered;
    Y_cluster_filtered.set_and_alloc(Y_cluster_new.ncols, filter_map.size, Y_cluster_new.order, AllocatorCPU_new::get_singleton());

    math::operations::submatrix_dnx_dnx_noncontig<T,I>::do_all(&X_cluster_new, &X_cluster_filtered, nullptr, &filter_map);

    applicator.apply(X_cluster_filtered, Y_cluster_filtered);

    math::operations::fill_dnx<T>::do_all(&Y_cluster_new, T{0});
    math::operations::supermatrix_dnx_dnx_noncontig<T,I>::do_all(&Y_cluster_filtered, &Y_cluster_new, nullptr, &filter_map);

    stacktimer::push("dual_synchronize");
    Y_cluster.synchronize();
    stacktimer::pop();

    stacktimer::pop();
    if(cfg.outer_timers) stacktimer::disable();
}



template<typename T, typename I>
void TotalFETIExplicitGeneralSchurGpu<T,I>::apply(const Matrix_Dual<T> &X_cluster, Matrix_Dual<T> &Y_cluster, const std::vector<std::vector<int>> &filter)
{
    if(cfg.outer_timers) stacktimer::enable();
    stacktimer::push("TotalFETIExplicitGeneralSchurGpu::apply (matrix,filter2)");

    Allocator_new * ator_2 = ((cfg.apply_where == 'G') ? (Allocator_new*)AllocatorHostPinned_new::get_singleton() : (Allocator_new*)AllocatorCPU_new::get_singleton());

    // orig filter: i-th rhs is handled by onyl a subset of domains
    // transposed: i-th domain handles only a subset of rhs
    std::vector<std::vector<I>> filter_transposed(n_domains);
    for(size_t idx_rhs = 0; idx_rhs < filter.size(); idx_rhs++) {
        for(int di : filter[idx_rhs]) {
            filter_transposed[di].push_back(idx_rhs);
        }
    }
    MultiVectorDenseData_new<I,I> my_filter = MultiVectorDenseData_new<I,I>::convert_from(filter_transposed, ator_2);

    MatrixDenseView_new<T> X_cluster_new = MatrixDenseView_new<T>::from_old(X_cluster).get_transposed_reordered_view();
    MatrixDenseView_new<T> Y_cluster_new = MatrixDenseView_new<T>::from_old(Y_cluster).get_transposed_reordered_view();

    applicator.apply(X_cluster_new, Y_cluster_new, &my_filter);
    
    stacktimer::push("dual_synchronize");
    Y_cluster.synchronize();
    stacktimer::pop();

    stacktimer::pop();
    if(cfg.outer_timers) stacktimer::disable();
}



template<typename T, typename I>
void TotalFETIExplicitGeneralSchurGpu<T,I>::toPrimal(const Vector_Dual<T> &x, std::vector<Vector_Dense<T> > &y)
{
    if(cfg.outer_timers) stacktimer::enable();
    stacktimer::push("TotalFETIExplicitGeneralSchurGpu::toPrimal");
    if(!cfg.inner_timers) stacktimer::disable();

    #pragma omp parallel for schedule(static,1)
    for (size_t di = 0; di < n_domains; ++di) {
        Vector_Dense<T,I> z;
        z.resize(y[di]);
        applyBt(feti, di, x, z, T{-1});
        math::add(z, T{1}, feti.f[di]);
        VectorDenseView_new<T> z_new = VectorDenseView_new<T>::from_old(z);
        VectorDenseView_new<T> y_new = VectorDenseView_new<T>::from_old(y[di]);
        domain_data[di].op_sc->solve_A11(z_new, y_new);
    }

    if(!cfg.inner_timers) stacktimer::enable();
    stacktimer::pop();
    if(cfg.outer_timers) stacktimer::disable();
}



template <typename T, typename I>
void TotalFETIExplicitGeneralSchurGpu<T,I>::BtL(const Vector_Dual<T> &x, std::vector<Vector_Dense<T> > &y)
{
    if(cfg.outer_timers) stacktimer::enable();
    stacktimer::push("TotalFETIExplicitGeneralSchurGpu::BtL");

    #pragma omp parallel for schedule(static,1)
    for (size_t d = 0; d < feti.K.size(); ++d) {
        math::set(y[d], T{0});
        math::spblas::applyT(y[d], T{1}, feti.B1[d], feti.D2C[d].data(), x);
    }

    stacktimer::pop();
    if(cfg.outer_timers) stacktimer::disable();
}



template<typename T, typename I>
void TotalFETIExplicitGeneralSchurGpu<T,I>::setup_config(config & cfg, const FETIConfiguration & feti_ecf_config)
{
    // defaults are set in config definition
    // if ecf value is auto, cfg value is not changed

    using ecf_config = DualopTotalfetiExplicitGeneralSchurGpuConfig;
    const ecf_config & ecf = feti_ecf_config.dualop_totalfeti_explicit_generalschur_gpu_config;

    switch(ecf.mainloop_update_split) {
        case ecf_config::MAINLOOP_UPDATE_SPLIT::AUTO: break;
        case ecf_config::MAINLOOP_UPDATE_SPLIT::COMBINED: cfg.mainloop_update_split = 'C'; break;
        case ecf_config::MAINLOOP_UPDATE_SPLIT::SEPARATE: cfg.mainloop_update_split = 'S'; break;
    }

    switch(ecf.synchronize_after_update_mainloop) {
        case ecf_config::AUTOBOOL::AUTO: break;
        case ecf_config::AUTOBOOL::TRUE:  cfg.gpu_wait_after_mainloop_update = true;  break;
        case ecf_config::AUTOBOOL::FALSE: cfg.gpu_wait_after_mainloop_update = false; break;
    }

    switch(ecf.timers_outer) {
        case ecf_config::AUTOBOOL::AUTO: break;
        case ecf_config::AUTOBOOL::TRUE:  cfg.outer_timers = true;  break;
        case ecf_config::AUTOBOOL::FALSE: cfg.outer_timers = false; break;
    }

    switch(ecf.timers_inner) {
        case ecf_config::AUTOBOOL::AUTO: break;
        case ecf_config::AUTOBOOL::TRUE:  cfg.inner_timers = true;  break;
        case ecf_config::AUTOBOOL::FALSE: cfg.inner_timers = false; break;
    }

    switch(ecf.print_config) {
        case ecf_config::AUTOBOOL::AUTO: break;
        case ecf_config::AUTOBOOL::TRUE:  cfg.print_config = true;  break;
        case ecf_config::AUTOBOOL::FALSE: cfg.print_config = false; break;
    }

    switch(ecf.order_F) {
        case ecf_config::MATRIX_ORDER::AUTO: break;
        case ecf_config::MATRIX_ORDER::ROW_MAJOR: cfg.order_F = 'R'; break;
        case ecf_config::MATRIX_ORDER::COL_MAJOR: cfg.order_F = 'C'; break;
    }

    switch(ecf.schur_impl) {
        case ecf_config::SCHUR_IMPL::AUTO: break;
        case ecf_config::SCHUR_IMPL::MANUAL_SIMPLE: cfg.schur_impl = schur_impl_t::manual_simple; break;
        case ecf_config::SCHUR_IMPL::TRIANGULAR:    cfg.schur_impl = schur_impl_t::triangular;    break;
    }

    switch(ecf.apply_where) {
        case ecf_config::CPU_GPU::AUTO: cfg.apply_where = 'G'; break;
        case ecf_config::CPU_GPU::CPU:  cfg.apply_where = 'C'; break;
        case ecf_config::CPU_GPU::GPU:  cfg.apply_where = 'G'; break;
    }

    switch(ecf.apply_wait_intermediate) {
        case ecf_config::AUTOBOOL::AUTO:  cfg.apply_wait_intermediate = false; break;
        case ecf_config::AUTOBOOL::TRUE:  cfg.apply_wait_intermediate = true;  break;
        case ecf_config::AUTOBOOL::FALSE: cfg.apply_wait_intermediate = false; break;
    }
}



#define INSTANTIATE_T_I(T,I) \
template class TotalFETIExplicitGeneralSchurGpu<T,I>;

    #define INSTANTIATE_T(T) \
    INSTANTIATE_T_I(T, int32_t) \
    /* INSTANTIATE_T_I(T, int64_t) */

        /* INSTANTIATE_T(float) */ \
        INSTANTIATE_T(double) \
        /* INSTANTIATE_T(std::complex<float>) */ \
        /* INSTANTIATE_T(std::complex<double>) */

    #undef INSTANTIATE_T
#undef INSTANTIATE_T_I

}

