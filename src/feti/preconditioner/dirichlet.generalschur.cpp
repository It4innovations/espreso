
#include "feti/preconditioner/dirichlet.generalschur.h"

#include "esinfo/ecfinfo.h"
#include "basis/utilities/minmaxavg.h"
#include "math/operations/mv_dnx.h"
#include "math/operations/sorting_permutation.h"
#include "math/primitives_new/allocator_new.h"
#include "math/wrappers/math.blas.h"
#include "basis/utilities/stacktimer.h"


namespace espreso {



template<typename T, typename I>
DirichletGeneralSchur<T,I>::DirichletGeneralSchur(FETI<T> &feti, char assemble_apply_where_)
    : Preconditioner<T>(feti), assemble_apply_where(assemble_apply_where_)
{
    setup_config();
}



template<typename T, typename I>
DirichletGeneralSchur<T,I>::~DirichletGeneralSchur()
{
    if(assemble_apply_where == 'G' && feti.configuration.gpu_use_graph && called_update) {
        for(auto & data : domain_data) {
            gpu::mgm::graph_destroy(data.op_sc_gpu_graph);
        }
    }
}



template<typename T, typename I>
void DirichletGeneralSchur<T,I>::info()
{
    eslog::info(" = DIRICHLET PRECONDITIONER USING GENERAL SCHUR OPERATION ON %cPU                             = \n", assemble_apply_where);

    if(cfg.print_config) {
        auto order_to_string = [](char order){ switch(order){ case 'R': return "ROW_MAJOR"; case 'C': return "COL_MAJOR"; default: return "UNDEFINED"; }};
        auto bool_to_string = [](bool val){ return val ? "TRUE" : "FALSE";};
        auto schur_impl_cpu_to_string = [](schur_impl_cpu_t schur_impl){ switch(schur_impl) { case schur_impl_cpu_t::autoselect: return "autoselect"; case schur_impl_cpu_t::manual_simple: return "manual_simple"; case schur_impl_cpu_t::triangular: return "triangular"; case schur_impl_cpu_t::mklpardiso: return "mklpardiso"; case schur_impl_cpu_t::sparse_solver: return "sparse_solver"; case schur_impl_cpu_t::mumps: return "mumps"; case schur_impl_cpu_t::pastix: return "pastix"; default: return "UNDEFINED"; }};
        auto schur_impl_cpu_to_string_actual = [](schur_impl_cpu_t schur_impl){ return math::operations::schur_csx_dny<T,I>::make(schur_impl)->get_name(); };
        auto schur_impl_gpu_to_string = [](schur_impl_gpu_t schur_impl){ switch(schur_impl) { case schur_impl_gpu_t::autoselect: return "autoselect"; case schur_impl_gpu_t::manual_simple: return "manual_simple"; case schur_impl_gpu_t::triangular: return "triangular"; default: return "UNDEFINED"; } };
        auto schur_impl_gpu_to_string_actual = [](schur_impl_gpu_t schur_impl){ return gpu::operations::schur_hcsx_ddny<T,I>::make(schur_impl)->get_name(); };

        eslog::info(" =   %-50s       %+30s = \n", "inner_timers", bool_to_string(cfg.inner_timers));
        eslog::info(" =   %-50s       %+30s = \n", "outer_timers", bool_to_string(cfg.outer_timers));
        eslog::info(" =   %-50s       %+30s = \n", "order_sc", order_to_string(cfg.order_sc));
        eslog::info(" =   %-50s       %+30s = \n", "schur implementation cpu", schur_impl_cpu_to_string(cfg.schur_impl_cpu));
        eslog::info(" =   %-50s       %+30s = \n", "schur implementation cpu actual", schur_impl_cpu_to_string_actual(cfg.schur_impl_cpu));
        eslog::info(" =   %-50s       %+30s = \n", "schur implementation gpu", schur_impl_gpu_to_string(cfg.schur_impl_gpu));
        eslog::info(" =   %-50s       %+30s = \n", "schur implementation gpu actual", schur_impl_gpu_to_string_actual(cfg.schur_impl_gpu));
    }
    eslog::info(minmaxavg<size_t>::compute_from_allranks(domain_data.begin(), domain_data.end(), [](const per_domain_data & data){ return data.n_dofs_surface; }).to_string("  Domain surface [dofs]").c_str());
    eslog::info(minmaxavg<size_t>::compute_from_allranks(domain_data.begin(), domain_data.end(), [](const per_domain_data & data){ return data.n_dofs_internal; }).to_string("  Domain interior [dofs]").c_str());
    eslog::info(" = ----------------------------------------------------------------------------------------- = \n");
}



template<typename T, typename I>
void DirichletGeneralSchur<T,I>::set(const step::Step &/*step*/)
{
    if(cfg.outer_timers) stacktimer::enable();
    stacktimer::push("DirichletGeneralSchur::set");

    n_domains = feti.K.size();

    domain_data.resize(n_domains);

    if(assemble_apply_where == 'G') {
        feti.gpu.glag_resource->begin_usage();
    }

    if(!cfg.inner_timers) stacktimer::disable();
    #pragma omp parallel for schedule(static,1)
    for(size_t di = 0; di < n_domains; di++) {
        per_domain_data & my = domain_data[di];

        stacktimer::info("subdomain %zu", di);

        my.K_new = MatrixCsxView_new<T,I>::from_old(feti.K[di]);
        my.B_new = MatrixCsxView_new<T,I>::from_old(feti.B1[di]);
        if(my.B_new.order != 'R') eslog::error("B_new is assumed to have row major order\n");

        my.n_dofs_domain = my.K_new.nrows;

        my.perm_surface_to_botright.set_and_alloc(my.n_dofs_domain, AllocatorCPU_new::get_singleton());

        {
            VectorDenseData_new<I> surface_indices;
            surface_indices.set_and_alloc(my.n_dofs_domain, AllocatorCPU_new::get_singleton());
            std::fill_n(surface_indices.vals, surface_indices.size, I{0});
            for(size_t i = 0; i < my.B_new.nnz; i++) {
                I col = my.B_new.idxs[i];
                surface_indices.vals[col] = I{1};
            }

            my.n_dofs_surface = std::count_if(surface_indices.vals, surface_indices.vals + surface_indices.size, [](I x){ return x != 0; });
            my.n_dofs_internal = my.n_dofs_domain - my.n_dofs_surface;
            
            math::operations::sorting_permutation<I,I>::do_all(&surface_indices, &my.perm_surface_to_botright);
        }

        my.map_domain_to_surface.set_and_alloc(my.n_dofs_domain, AllocatorCPU_new::get_singleton());
        std::fill_n(my.map_domain_to_surface.vals, my.map_domain_to_surface.size, std::numeric_limits<I>::max());
        for(size_t i = 0; i < my.n_dofs_domain; i++) {
            my.map_domain_to_surface.vals[i] = my.perm_surface_to_botright.src_to_dst[i] - my.n_dofs_internal;
        }

        my.Kperm.set_and_alloc(my.n_dofs_domain, my.n_dofs_domain, my.K_new.nnz, my.K_new.order, AllocatorCPU_new::get_singleton());
        my.Kperm.prop = my.K_new.prop;

        my.op_perm_K.set_matrix_src(&my.K_new);
        my.op_perm_K.set_matrix_dst(&my.Kperm);
        my.op_perm_K.set_perm_rows(&my.perm_surface_to_botright);
        my.op_perm_K.set_perm_cols(&my.perm_surface_to_botright);
        my.op_perm_K.perform_pattern();

        Allocator_new * ator_wz = (assemble_apply_where == 'G') ? (Allocator_new*)AllocatorHostPinned_new::get_singleton() : (Allocator_new*)AllocatorCPU_new::get_singleton();
        my.apply_w.set_and_alloc(my.n_dofs_surface, ator_wz);
        my.apply_z.set_and_alloc(my.n_dofs_surface, ator_wz);
        if(assemble_apply_where == 'G') {
            size_t qi = di % feti.gpu.queues.size();
            my.apply_w_gpu.set_and_alloc(my.n_dofs_surface, feti.gpu.ators_persistent[qi].get());
            my.apply_z_gpu.set_and_alloc(my.n_dofs_surface, feti.gpu.ators_persistent[qi].get());
        }
    }
    if(!cfg.inner_timers) stacktimer::enable();

    are_all_hermitian = std::all_of(domain_data.begin(), domain_data.end(), [](const per_domain_data & my) { return is_hermitian<T>(my.K_new.prop.symm); });
    if(are_all_hermitian) {
        sc_allocated.resize((n_domains - 1) / 2 + 1);
        std::vector<size_t> domain_idxs_sorted_by_sc_size_desc(n_domains);
        for(size_t di = 0; di < n_domains; di++) {
            domain_idxs_sorted_by_sc_size_desc[di] = di;
        }
        std::sort(domain_idxs_sorted_by_sc_size_desc.rbegin(), domain_idxs_sorted_by_sc_size_desc.rend(), [&](size_t dl, size_t dr){ return domain_data[dl].n_dofs_surface < domain_data[dr].n_dofs_surface; });
        for(size_t i = 0; i < n_domains; i++) {
            size_t di = domain_idxs_sorted_by_sc_size_desc[i];
            Allocator_new * ator_sc = ((assemble_apply_where == 'G') ? (Allocator_new*)feti.gpu.ators_persistent[di % feti.gpu.queues.size()].get() : (Allocator_new*)AllocatorCPU_new::get_singleton());
            size_t di_bigger = domain_idxs_sorted_by_sc_size_desc[(i / 2) * 2];
            size_t allocated_sc_index = i / 2;
            MatrixDenseData_new<T> & sc_allocd = sc_allocated[allocated_sc_index];
            per_domain_data & data_bigger = domain_data[di_bigger];
            per_domain_data & data_di = domain_data[di];
            if(di == di_bigger) {
                sc_allocd.set_and_alloc(data_bigger.n_dofs_surface + (cfg.order_sc == 'R'), data_bigger.n_dofs_surface + (cfg.order_sc == 'C'), cfg.order_sc, ator_sc);
            }
            if(di == di_bigger) {
                data_di.sc = sc_allocd.get_submatrix_view(0, data_di.n_dofs_surface, 0, data_di.n_dofs_surface);
                data_di.sc.prop.uplo = (sc_allocd.order == 'R') ? 'U' : 'L';
            }
            else {
                data_di.sc = sc_allocd.get_submatrix_view((int)(cfg.order_sc == 'R'), data_di.n_dofs_surface + (int)(cfg.order_sc == 'R'), (int)(cfg.order_sc == 'C'), data_di.n_dofs_surface + (int)(cfg.order_sc == 'C'));
                data_di.sc.prop.uplo = (sc_allocd.order == 'R') ? 'L' : 'U';
            }
            data_di.sc.prop.symm = MatrixSymmetry_new::hermitian;
        }
    }
    else {
        sc_allocated.resize(n_domains);
        for(size_t di = 0; di < n_domains; di++) {
            Allocator_new * ator_sc = ((assemble_apply_where == 'G') ? (Allocator_new*)feti.gpu.ators_persistent[di % feti.gpu.queues.size()].get() : (Allocator_new*)AllocatorCPU_new::get_singleton());
            per_domain_data & my = domain_data[di];
            sc_allocated[di].set_and_alloc(my.n_dofs_surface, my.n_dofs_surface, cfg.order_sc, ator_sc);
            my.sc = sc_allocated[di];
        }
    }

    if(!cfg.inner_timers) stacktimer::disable();
    #pragma omp parallel for schedule(static,1)
    for(size_t di = 0; di < n_domains; di++) {
        per_domain_data & my = domain_data[di];

        stacktimer::info("subdomain %zu", di);

        if(assemble_apply_where == 'C') {
            my.op_sc = math::operations::schur_csx_dny<T,I>::make(cfg.schur_impl_cpu);
            my.op_sc->set_coefficients(utils::remove_complex_t<T>{1});
            my.op_sc->set_matrix(&my.Kperm, my.n_dofs_surface);
            my.op_sc->set_sc(&my.sc);
            my.op_sc->set_need_solve_A11(false);
            my.op_sc->preprocess();
        }
        if(assemble_apply_where == 'G') {
            size_t qi = di % feti.gpu.queues.size();
            AllocatorGLAGtemporary_new ator_tmp_glag(*feti.gpu.glag_resource, qi);

            my.op_sc_gpu = gpu::operations::schur_hcsx_ddny<T,I>::make(cfg.schur_impl_gpu);
            my.op_sc_gpu->set_handles(feti.gpu.handles_spblas[qi], feti.gpu.handles_dnblas[qi]);
            my.op_sc_gpu->set_coefficients(utils::remove_complex_t<T>{1});
            my.op_sc_gpu->set_matrix(&my.Kperm, my.n_dofs_surface);
            my.op_sc_gpu->set_sc(&my.sc);
            my.op_sc_gpu->set_need_solve_A11(false);
            my.op_sc_gpu->preprocess_submit(feti.gpu.queues[qi], feti.gpu.ators_persistent[qi].get(), &ator_tmp_glag);

            if(feti.configuration.gpu_use_graph && (gpu::mgm::get_implementation() != gpu::mgm::gpu_wrapper_impl::ROCM)) {
                AllocatorSinglePointer_new::alloc_from_with_scope(&ator_tmp_glag, my.op_sc_gpu->get_wss_tmp_perform(), [&](AllocatorSinglePointer_new & ator){
                    my.op_sc_gpu_graph = gpu::mgm::graph_create_capture([&](gpu::mgm::queue & q_tmp){
                        my.op_sc_gpu->perform_3_submit(q_tmp, &ator);
                    });
                });
            }

            if(is_hermitian<T>(my.sc.prop.symm)) {
                my.d_op_hemv = gpu::operations::hemv_ddnx<T>::make();
                my.d_op_hemv->set_handles(feti.gpu.handles_dnblas[qi]);
                my.d_op_hemv->set_matrix_A(&my.sc);
                my.d_op_hemv->set_vector_x(&my.apply_w_gpu);
                my.d_op_hemv->set_vector_y(&my.apply_z_gpu);
                my.d_op_hemv->set_coefficients(T{1}, T{0});
                my.d_op_hemv->preprocess_submit(feti.gpu.queues[qi], feti.gpu.ators_persistent[qi].get(), &ator_tmp_glag);
            } else {
                my.d_op_gemv = gpu::operations::gemv_ddnx<T>::make();
                my.d_op_gemv->set_handles(feti.gpu.handles_dnblas[qi]);
                my.d_op_gemv->set_matrix_A(&my.sc);
                my.d_op_gemv->set_vector_x(&my.apply_w_gpu);
                my.d_op_gemv->set_vector_y(&my.apply_z_gpu);
                my.d_op_gemv->set_coefficients(T{1}, T{0});
                my.d_op_gemv->preprocess_submit(feti.gpu.queues[qi], feti.gpu.ators_persistent[qi].get(), &ator_tmp_glag);
            }
        }
    }
    if(!cfg.inner_timers) stacktimer::enable();
    if((assemble_apply_where == 'G') && feti.configuration.gpu_use_graph && (gpu::mgm::get_implementation() == gpu::mgm::gpu_wrapper_impl::ROCM)) {
        // HIP/ROCm has issues with capturing and hipFreeAsync and hipHostMalloc
        // so I cannot mix capture with preprocess (because hipHostMalloc) and cannot run in parallel (because hipFreeAsync from another domain's glag)
        // the tmp workspace pointer does not matter here, it should only be a properly allocated device pointer
        stacktimer::push("graph capture special for ROCm");
        size_t max_wss_tmp_perform = utils::transform_max(domain_data.begin(), domain_data.end(), [](auto & my){ return my.op_sc_gpu->get_wss_tmp_perform(); });
        void * tmp_ptr = feti.gpu.glag_resource->alloc_temporary(0, max_wss_tmp_perform);
        if(!cfg.inner_timers) stacktimer::disable();
        #pragma omp parallel for schedule(static,1)
        for(size_t di = 0; di < n_domains; di++) {
            per_domain_data & my = domain_data[di];
            AllocatorSinglePointer_new ator_tmp(AllocatorGPU_new::get_singleton(), tmp_ptr, max_wss_tmp_perform);
            my.op_sc_gpu_graph = gpu::mgm::graph_create_capture([&](gpu::mgm::queue & q_tmp){
                my.op_sc_gpu->perform_3_submit(q_tmp, &ator_tmp);
            });
        }
        if(!cfg.inner_timers) stacktimer::enable();
        stacktimer::pop();
        feti.gpu.glag_resource->free_temporary(0, tmp_ptr);
    }

    if(assemble_apply_where == 'G') {
        feti.gpu.glag_resource->end_usage();
    }

    if(assemble_apply_where == 'G') {
        gpu::mgm::device_wait();
    }

    stacktimer::pop();
    if(cfg.outer_timers) stacktimer::disable();
}



template<typename T, typename I>
void DirichletGeneralSchur<T,I>::update(const step::Step &/*step*/)
{

    if(cfg.outer_timers) stacktimer::enable();
    stacktimer::push("DirichletGeneralSchur::update");

    std::vector<AllocatorSinglePointer_new> ators_gpu_tmp;
    size_t gpu_n_queues_update = 0;
    if(assemble_apply_where == 'G') {
        gpu_n_queues_update = feti.gpu_helper_reserve_tmp_memory(ators_gpu_tmp, [&](size_t di){
            return domain_data[di].op_sc_gpu->get_wss_tmp_perform();
        });
    }
    std::vector<std::mutex> queue_mutexes(gpu_n_queues_update);

    if(!cfg.inner_timers) stacktimer::disable();
    #pragma omp parallel for schedule(static,1)
    for(size_t di = 0; di < n_domains; di++) {
        per_domain_data & my = domain_data[di];

        stacktimer::info("subdomain %zu", di);

        my.op_perm_K.perform_values();

        if(assemble_apply_where == 'C') {
            my.op_sc->perform();
        }
        if(assemble_apply_where == 'G') {
            size_t qi = di % gpu_n_queues_update;

            my.op_sc_gpu->perform_1();
            my.op_sc_gpu->perform_2();
            {
                std::unique_lock<std::mutex> lock(queue_mutexes[qi]);
                if(feti.configuration.gpu_use_graph) {
                    if(!called_update) {
                        gpu::mgm::graph_update_recapture(my.op_sc_gpu_graph, [&](gpu::mgm::queue & q_tmp){
                            my.op_sc_gpu->perform_3_submit(q_tmp, &ators_gpu_tmp[qi]);
                        });
                    }
                    gpu::mgm::graph_submit(feti.gpu.queues[qi], my.op_sc_gpu_graph);
                } else {
                    my.op_sc_gpu->perform_3_submit(feti.gpu.queues[qi], &ators_gpu_tmp[qi]);
                }
            }
        }
    }
    if(!cfg.inner_timers) stacktimer::enable();

    if(assemble_apply_where == 'G') {
        gpu::mgm::device_wait();
    }

    called_update = true;

    stacktimer::pop();
    if(cfg.outer_timers) stacktimer::disable();
}



template<typename T, typename I>
void DirichletGeneralSchur<T,I>::apply(const Vector_Dual<T> &x, Vector_Dual<T> &y)
{
    if(cfg.outer_timers) stacktimer::enable();
    stacktimer::push("DirichletGeneralSchur::apply");

    // TODO improve on gpu

    std::vector<AllocatorSinglePointer_new> ators_tmp_gpu;
    size_t n_queues_apply = 0;
    if(assemble_apply_where == 'G') {
        n_queues_apply = feti.gpu_helper_reserve_tmp_memory(ators_tmp_gpu, [&](size_t di){
            auto & my = domain_data[di];
            if(is_hermitian<T>(my.sc.prop.symm)) {
                return my.d_op_hemv->get_wss_tmp_perform();
            } else {
                return my.d_op_gemv->get_wss_tmp_perform();
            }
        });
    }
    std::vector<std::mutex> gpu_mutexes(n_queues_apply);

    std::fill_n(y.vals, y.size, T{0});
    
    stacktimer::push("apply_all_subdomains");
    if(!cfg.inner_timers) stacktimer::disable();
    #pragma omp parallel for schedule(static,1)
    for(size_t di = 0; di < n_domains; di++) {
        per_domain_data & my = domain_data[di];
        std::vector<int> & myD2C = feti.D2C[di];

        stacktimer::push("apply subdomain");

        stacktimer::push("C2D,Bt,restrict");
        std::fill_n(my.apply_w.vals, my.apply_w.size, T{0});

        // x -> select domain dofs from dual vector, apply Bt, select surface dofs -> apply_w
        for(size_t r = 0; r < my.B_new.nrows; r++) {
            I start = my.B_new.ptrs[r];
            I end = my.B_new.ptrs[r+1];
            for(I i = start; i < end; i++) {
                I c = my.B_new.idxs[i];
                T v = my.B_new.vals[i];
                I idx_x = myD2C[r];
                I idx_w = my.map_domain_to_surface.vals[c];

                my.apply_w.vals[idx_w] += v * x.vals[idx_x];
            }
        }
        stacktimer::pop();

        // apply_w -> apply SC -> apply_z
        stacktimer::push("mv");
        if(assemble_apply_where == 'C') {
            math::operations::mv_dnx<T>::do_all(&my.sc, &my.apply_w, &my.apply_z, T{1}, T{0});
        }
        if(assemble_apply_where == 'G') {
            size_t qi = di % n_queues_apply;
            std::unique_lock<std::mutex> lock(gpu_mutexes[qi]);

            gpu::mgm::queue & q = feti.gpu.queues[qi];
            gpu::mgm::copy_submit(q, my.apply_w, my.apply_w_gpu);
            if(is_hermitian<T>(my.sc.prop.symm)) {
                my.d_op_hemv->perform_submit(q, &ators_tmp_gpu[qi]);
            } else {
                my.d_op_gemv->perform_submit(q, &ators_tmp_gpu[qi]);
            }
            gpu::mgm::copy_submit(q, my.apply_z_gpu, my.apply_z);
            gpu::mgm::queue_wait(q);
        }
        stacktimer::pop();

        // apply_z -> extend surface to domain, apply B, distribute to dual vector -> y
        stacktimer::push("extend,B,D2C");
        for(size_t r = 0; r < my.B_new.nrows; r++) {
            I start = my.B_new.ptrs[r];
            I end = my.B_new.ptrs[r+1];
            for(I i = start; i < end; i++) {
                I c = my.B_new.idxs[i];
                T v = my.B_new.vals[i];
                I idx_z = my.map_domain_to_surface.vals[c];
                I idx_y = myD2C[r];

                utils::atomic_add<T>(y.vals[idx_y], v * my.apply_z.vals[idx_z]);
            }
        }
        stacktimer::pop();

        stacktimer::pop();
    }
    if(!cfg.inner_timers) stacktimer::enable();
    stacktimer::pop();
    
    y.synchronize();

    stacktimer::pop();
    if(cfg.outer_timers) stacktimer::disable();
}



template<typename T, typename I>
void DirichletGeneralSchur<T,I>::setup_config()
{
    using ecf_config = DirichletGeneralSchurConfig;
    const ecf_config & ecf = feti.configuration.dirichlet_generalschur_config;

    switch(ecf.timers_outer) {
        case ecf_config::AUTOBOOL::AUTO:  cfg.outer_timers = false; break;
        case ecf_config::AUTOBOOL::TRUE:  cfg.outer_timers = true;  break;
        case ecf_config::AUTOBOOL::FALSE: cfg.outer_timers = false; break;
    }

    switch(ecf.timers_inner) {
        case ecf_config::AUTOBOOL::AUTO:  cfg.inner_timers = false; break;
        case ecf_config::AUTOBOOL::TRUE:  cfg.inner_timers = true;  break;
        case ecf_config::AUTOBOOL::FALSE: cfg.inner_timers = false; break;
    }

    switch(ecf.print_config) {
        case ecf_config::AUTOBOOL::AUTO:  cfg.print_config = false; break;
        case ecf_config::AUTOBOOL::TRUE:  cfg.print_config = true;  break;
        case ecf_config::AUTOBOOL::FALSE: cfg.print_config = false; break;
    }

    switch(ecf.order_sc) {
        case ecf_config::MATRIX_ORDER::AUTO:      cfg.order_sc = 'R'; break;
        case ecf_config::MATRIX_ORDER::ROW_MAJOR: cfg.order_sc = 'R'; break;
        case ecf_config::MATRIX_ORDER::COL_MAJOR: cfg.order_sc = 'C'; break;
    }

    switch(ecf.schur_impl_cpu) {
        case ecf_config::SCHUR_IMPL_CPU::AUTO:          cfg.schur_impl_cpu = schur_impl_cpu_t::autoselect;    break;
        case ecf_config::SCHUR_IMPL_CPU::MANUAL_SIMPLE: cfg.schur_impl_cpu = schur_impl_cpu_t::manual_simple; break;
        case ecf_config::SCHUR_IMPL_CPU::TRIANGULAR:    cfg.schur_impl_cpu = schur_impl_cpu_t::triangular;    break;
        case ecf_config::SCHUR_IMPL_CPU::MKLPARDISO:    cfg.schur_impl_cpu = schur_impl_cpu_t::mklpardiso;    break;
        case ecf_config::SCHUR_IMPL_CPU::SPARSE_SOLVER: cfg.schur_impl_cpu = schur_impl_cpu_t::sparse_solver; break;
        case ecf_config::SCHUR_IMPL_CPU::MUMPS:         cfg.schur_impl_cpu = schur_impl_cpu_t::mumps;         break;
        case ecf_config::SCHUR_IMPL_CPU::PASTIX:        cfg.schur_impl_cpu = schur_impl_cpu_t::pastix;        break;
    }

    switch(ecf.schur_impl_gpu) {
        case ecf_config::SCHUR_IMPL_GPU::AUTO:          cfg.schur_impl_gpu = schur_impl_gpu_t::autoselect;    break;
        case ecf_config::SCHUR_IMPL_GPU::MANUAL_SIMPLE: cfg.schur_impl_gpu = schur_impl_gpu_t::manual_simple; break;
        case ecf_config::SCHUR_IMPL_GPU::TRIANGULAR:    cfg.schur_impl_gpu = schur_impl_gpu_t::triangular;    break;
    }
}



#define INSTANTIATE_T_I(T,I) \
template struct DirichletGeneralSchur<T,I>;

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
