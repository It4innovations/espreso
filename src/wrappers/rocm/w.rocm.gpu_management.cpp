
#ifdef HAVE_ROCM
#ifdef ESPRESO_USE_WRAPPER_GPU_ROCM

#include "gpu/gpu_management.h"
#include "common_rocm_mgm.h"
#include "math/primitives_new/allocator_new.h"

#include <omp.h>
#include <complex>



namespace espreso {
namespace gpu {
namespace mgm {

    device current_device;

    gpu_wrapper_impl get_implementation()
    {
        return gpu_wrapper_impl::ROCM;
    }

    bool is_available()
    {
        int device_count;
        hipError_t err = hipGetDeviceCount(&device_count);
        return (err == hipSuccess) && (device_count > 0);
    }

    device get_device_by_mpi(int mpi_rank, int mpi_size)
    {
        int device_count;
        CHECK(hipGetDeviceCount(&device_count));

        int my_gpu_idx = gpu::mgm::_internal_get_local_gpu_idx(device_count);

        device dev = std::make_shared<_device>();
        dev->gpu_idx = my_gpu_idx;

        return dev;
    }

    void init_gpu(device & d)
    {
        CHECK(hipSetDevice(d->gpu_idx));
        CHECK(hipSetDeviceFlags(hipDeviceScheduleYield));
        CHECK(hipFree(nullptr));
        {
            hipMemPool_t mempool;
            CHECK(hipDeviceGetDefaultMemPool(&mempool, d->gpu_idx));

            int zero = 0;
            int one = 1;
            CHECK(hipMemPoolSetAttribute(mempool, hipMemPoolReuseFollowEventDependencies, &zero));
            CHECK(hipMemPoolSetAttribute(mempool, hipMemPoolReuseAllowOpportunistic, &one));
            CHECK(hipMemPoolSetAttribute(mempool, hipMemPoolReuseAllowInternalDependencies, &zero));
        }
        CHECK(hipDeviceSynchronize());
    }

    void set_device(device & d)
    {
        current_device = d;
        #pragma omp parallel
        {
            CHECK(hipSetDevice(d->gpu_idx));
        }
    }

    void queue_create(queue & q)
    {
        q = std::make_shared<_queue>();
        CHECK(hipStreamCreate(&q->stream));
    }
    void queue_destroy(queue & q)
    {
        CHECK(hipStreamDestroy(q->stream));
        q.reset();
    }

    void queue_async_barrier(const std::vector<queue> & waitfor, const std::vector<queue> & waitin)
    {
        // made mainly for 1:N or N:1 scenarios
        std::vector<hipEvent_t> events(waitfor.size());
        for(size_t i = 0; i < waitfor.size(); i++) {
            CHECK(hipEventCreate(&events[i]));
            CHECK(hipEventRecord(events[i], waitfor[i]->stream));
        }
        for(size_t j = 0; j < waitin.size(); j++) {
            for(size_t k = 0; k < events.size(); k++) {
                CHECK(hipStreamWaitEvent(waitin[j]->stream, events[k], 0));
            }
        }
        for(size_t k = 0; k < events.size(); k++) {
            CHECK(hipEventDestroy(events[k]));
        }
    }

    void queue_wait(queue & q)
    {
        CHECK(hipStreamSynchronize(q->stream));
    }

    void device_wait()
    {
        CHECK(hipDeviceSynchronize());
    }

    size_t get_device_memory_capacity()
    {
        hipDeviceProp_t props;
        int gpu_idx;
        CHECK(hipGetDevice(&gpu_idx));
        CHECK(hipGetDeviceProperties(&props, gpu_idx));
        return props.totalGlobalMem;
    }

    size_t get_device_memory_free()
    {
        size_t size_free;
        size_t size_total;
        CHECK(hipMemGetInfo(&size_free, &size_total));
        return size_free;
    }

    size_t get_natural_pitch_align()
    {
        return 512;
    }

    void * memalloc_device(size_t num_bytes)
    {
        void * ptr;
        // CHECK(hipMalloc(&ptr, num_bytes));
        CHECK(hipDeviceSynchronize());
        CHECK(hipMallocAsync(&ptr, num_bytes, 0));
        CHECK(hipDeviceSynchronize());
        return ptr;
    }

    void memfree_device(void * ptr)
    {
        CHECK(hipFree(ptr));
    }

    void memalloc_device_max(void * & memory, size_t & memory_size_B, size_t max_needed)
    {
        size_t keep_free_percent = 5;
        size_t size_free;
        size_t size_total;
        CHECK(hipMemGetInfo(&size_free, &size_total));
        size_t can_allocate_max = ((100 - keep_free_percent) * size_free) / 100;
        memory_size_B = std::min(can_allocate_max, max_needed);
        CHECK(hipMalloc(&memory, memory_size_B));
    }

    struct small_host_alloc_manager
    {
        // persistent allocations, will not be deleted to save bookkeeping overheads
        static constexpr size_t arena_size = size_t{32} << 20;
        static constexpr size_t small_limit = 8192;
        std::vector<AllocatorArena_new> arenas;
        std::mutex mtx;
        small_host_alloc_manager() = default;
        ~small_host_alloc_manager() {
            for(auto & arena : arenas) {
                CHECK(hipHostFree(arena.get_base_pointer()));
            }
        }
    };
    small_host_alloc_manager sham;

    void * memalloc_hostpinned(size_t num_bytes)
    {
        if(num_bytes < small_host_alloc_manager::small_limit) {
            std::lock_guard<std::mutex> lock(sham.mtx);
            if(sham.arenas.size() == 0 || sham.arenas.back().get_remaining_capacity() < num_bytes) {
                void * ptr_arena = nullptr;
                CHECK(hipHostMalloc(&ptr_arena, small_host_alloc_manager::arena_size));
                sham.arenas.emplace_back(AllocatorHostPinned_new::get_singleton(), ptr_arena, small_host_alloc_manager::arena_size);
            }
            void * ptr = sham.arenas.back().alloc(num_bytes);
            return ptr;
        }
        void * ptr;
        CHECK(hipHostMalloc(&ptr, num_bytes));
        return ptr;
    }

    void memfree_hostpinned(void * ptr)
    {
        {
            std::lock_guard<std::mutex> lock(sham.mtx);
            for(auto & arena : sham.arenas) {
                if(ptr >= arena.get_base_pointer() && ptr < utils::pointer_advance(arena.get_base_pointer(), sham.arena_size)) {
                    return;
                }
            }
        }

        CHECK(hipHostFree(ptr));
    }

    void * memalloc_device_async(queue & q, size_t num_bytes, mempool * mp)
    {
        void * ptr = nullptr;
        if(mp == nullptr) {
            CHECK(hipMallocAsync(&ptr, num_bytes, q->stream));
        } else {
            CHECK(hipMallocFromPoolAsync(&ptr, num_bytes, (*mp)->mp, q->stream));
        }
        return ptr;
    }

    void memfree_device_async(queue & q, void * ptr)
    {
        CHECK(hipFreeAsync(ptr, q->stream));
        CHECK(hipStreamSynchronize(q->stream)); // workaround for the memory pool fragmentation issue
    }

    void memalloc_device_async_mempool_grow(mempool * mp)
    {
        size_t threshold = std::numeric_limits<size_t>::max();
        if(mp == nullptr) {
            hipMemPool_t mempool;
            CHECK(hipDeviceGetDefaultMemPool(&mempool, current_device->gpu_idx));
            CHECK(hipMemPoolSetAttribute(mempool, hipMemPoolAttrReleaseThreshold, &threshold));
        } else {
            CHECK(hipMemPoolSetAttribute((*mp)->mp, hipMemPoolAttrReleaseThreshold, &threshold));
        }
    }

    void memalloc_device_async_mempool_shrink(mempool * mp)
    {
        size_t threshold = 0;
        if(mp == nullptr) {
            hipMemPool_t mempool;
            CHECK(hipDeviceGetDefaultMemPool(&mempool, current_device->gpu_idx));
            CHECK(hipMemPoolSetAttribute(mempool, hipMemPoolAttrReleaseThreshold, &threshold));
        } else {
            CHECK(hipMemPoolSetAttribute((*mp)->mp, hipMemPoolAttrReleaseThreshold, &threshold));
        }
    }

    void mempool_create(mempool & mp)
    {
        mp = std::make_shared<gpu::mgm::_mempool>();
        hipMemPoolProps props{};
        props.allocType = hipMemAllocationTypePinned;
        props.location.type = hipMemLocationTypeDevice;
        props.location.id = current_device->gpu_idx;
        CHECK(hipMemPoolCreate(&mp->mp, &props));
        int zero = 0;
        int one = 1;
        CHECK(hipMemPoolSetAttribute(mp->mp, hipMemPoolReuseFollowEventDependencies, &zero));
        CHECK(hipMemPoolSetAttribute(mp->mp, hipMemPoolReuseAllowOpportunistic, &one));
        CHECK(hipMemPoolSetAttribute(mp->mp, hipMemPoolReuseAllowInternalDependencies, &zero));
    }

    void mempool_destroy(mempool & mp)
    {
        CHECK(hipMemPoolDestroy(mp->mp));
        mp.reset();
    }

    void submit_host_function(queue & q, const std::function<void(void)> & f)
    {
        std::function<void(void)> * func_ptr = new std::function<void(void)>(f);

        CHECK(hipStreamAddCallback(q->stream, [](hipStream_t /*str*/, hipError_t /*err*/, void * arg){
            std::function<void(void)> * func_ptr = reinterpret_cast<std::function<void(void)>*>(arg);
            (*func_ptr)();
            delete func_ptr;
        }, func_ptr, 0));

        // hipLaunchHostFunc is still marked as beta in rocm-6.0.0
    }

    graph graph_create_capture(const std::function<void(queue&)> & f)
    {
        graph g = std::make_shared<_graph>();

        queue q_tmp;
        queue_create(q_tmp);
        CHECK(hipStreamBeginCapture(q_tmp->stream, hipStreamCaptureModeGlobal));
        q_tmp->is_capturing = true;
        f(q_tmp);
        q_tmp->is_capturing = false;
        CHECK(hipStreamEndCapture(q_tmp->stream, &g->graph));
        queue_destroy(q_tmp);
        CHECK(hipGraphInstantiateWithFlags(&g->graph_exec, g->graph, 0));

        return g;
    }

    void graph_update_recapture(graph & g, const std::function<void(queue&)> & f)
    {
        hipGraph_t graph_new;
        queue q_tmp;
        queue_create(q_tmp);
        CHECK(hipStreamBeginCapture(q_tmp->stream, hipStreamCaptureModeThreadLocal));
        q_tmp->is_capturing = true;
        f(q_tmp);
        q_tmp->is_capturing = false;
        CHECK(hipStreamEndCapture(q_tmp->stream, &graph_new));
        queue_destroy(q_tmp);
        hipGraphNode_t error_node;
        hipGraphExecUpdateResult info;
        CHECK(hipGraphExecUpdate(g->graph_exec, graph_new, &error_node, &info));
        if(info != hipGraphExecUpdateSuccess) {
            eslog::error("graph update failed: %d\n", info);
        }
        CHECK(hipGraphDestroy(g->graph));
        std::swap(g->graph, graph_new);
    }

    void graph_destroy(graph & g)
    {
        CHECK(hipGraphExecDestroy(g->graph_exec));
        CHECK(hipGraphDestroy(g->graph));
        g.reset();
    }

    void graph_submit(queue & q, graph & g)
    {
        CHECK(hipGraphLaunch(g->graph_exec, q->stream));
    }

    bool queue_is_graph_capturing(queue & q)
    {
        return q->is_capturing;
    }

    template<typename T>
    void copy_submit(queue & q, T * dst, T const * src, size_t num_elements)
    {
        size_t sizeof_T;
        if constexpr(std::is_same_v<T,void>) sizeof_T = 1;
        else sizeof_T = sizeof(T);
        size_t size = num_elements * sizeof_T;
        CHECK(hipMemcpyAsync(dst, src, size, hipMemcpyDefault, q->stream));
    }

    template<typename T, typename I, typename Ao, typename Ai>
    void copy_submit(queue & q, Vector_Dense<T,I,Ao> & output, const Vector_Dense<T,I,Ai> & input)
    {
        if(output.size != input.size) eslog::error("copy submit: output vector has wrong dimensions\n");
        copy_submit(q, output.vals, input.vals, input.size);
    }

    template<typename T, typename I, typename Ao, typename Ai>
    void copy_submit(queue & q, Matrix_Dense<T,I,Ao> & output, const Matrix_Dense<T,I,Ai> & input)
    {
        if(output.nrows != input.nrows || output.ncols != input.ncols) eslog::error("copy submit: output matrix has wrong dimensions\n");
        CHECK(hipMemcpy2DAsync(output.vals, output.get_ld() * sizeof(T), input.vals, input.get_ld() * sizeof(T), input.ncols * sizeof(T), input.nrows, hipMemcpyDefault, q->stream));
    }

    template<typename T, typename I, typename Ao, typename Ai>
    void copy_submit(queue & q, Matrix_CSR<T,I,Ao> & output, const Matrix_CSR<T,I,Ai> & input, bool copy_pattern, bool copy_vals)
    {
        if(output.nrows != input.nrows || output.ncols != input.ncols || output.nnz != input.nnz) eslog::error("copy submit: output matrix has wrong dimensions\n");
        if(copy_pattern) copy_submit(q, output.rows, input.rows, input.nrows+1);
        if(copy_pattern) copy_submit(q, output.cols, input.cols, input.nnz);
        if(copy_vals)    copy_submit(q, output.vals, input.vals, input.nnz);
    }

    template<typename T>
    void copy_submit(queue & q, PermutationView_new<T> & src, PermutationView_new<T> & dst)
    {
        if(src.size != dst.size) eslog::error("copy submit: output permutation has wrong dimensions\n");
        copy_submit(q, dst.src_to_dst, src.src_to_dst, src.size);
        copy_submit(q, dst.dst_to_src, src.dst_to_src, src.size);
    }

    template<typename T>
    void copy_submit(queue & q, VectorDenseView_new<T> & src, VectorDenseView_new<T> & dst)
    {
        if(src.size != dst.size) eslog::error("copy submit: output vector has wrong dimensions\n");
        copy_submit(q, dst.vals, src.vals, src.size);
    }

    template<typename T, typename I>
    void copy_submit(queue & q, MultiVectorDenseView_new<T,I> & src, MultiVectorDenseView_new<T,I> & dst, bool copy_pattern, bool copy_values)
    {
        if(src.num_vectors != dst.num_vectors || src.size != dst.size) eslog::error("copy submit: incompatible dimensions\n");
        if(copy_pattern) copy_submit(q, dst.offsets, src.offsets, src.num_vectors + 1);
        if(copy_values) copy_submit(q, dst.vals, src.vals, src.size);
    }

    template<typename T>
    void copy_submit(queue & q, MatrixDenseView_new<T> & src, MatrixDenseView_new<T> & dst)
    {
        if(dst.nrows != src.nrows || dst.ncols != src.ncols || dst.order != src.order) eslog::error("copy submit: matrices dont match\n");
        CHECK(hipMemcpy2DAsync(dst.vals, dst.ld * sizeof(T), src.vals, src.ld * sizeof(T), src.get_size_secdary() * sizeof(T), src.get_size_primary(), hipMemcpyDefault, q->stream));
    }

    template<typename T, typename I>
    void copy_submit(queue & q, MatrixCsxView_new<T,I> & src, MatrixCsxView_new<T,I> & dst, bool copy_pattern, bool copy_vals)
    {
        if(dst.nrows != src.nrows || dst.ncols != src.ncols || dst.nnz != src.nnz || dst.order != src.order) eslog::error("copy submit: matrices dont match\n");
        if(copy_pattern) copy_submit(q, dst.ptrs, src.ptrs, src.get_size_primary()+1);
        if(copy_pattern) copy_submit(q, dst.idxs, src.idxs, src.nnz);
        if(copy_vals)    copy_submit(q, dst.vals, src.vals, src.nnz);
    }

    void memset_submit(queue & q, void * ptr, size_t num_bytes, char val)
    {
        CHECK(hipMemsetAsync(ptr, val, num_bytes, q->stream));
    }

}
}
}

#include "gpu/gpu_management.inst.hpp"

#endif
#endif
