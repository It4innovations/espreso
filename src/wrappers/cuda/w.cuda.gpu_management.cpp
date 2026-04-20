
#ifdef HAVE_CUDA
#ifdef ESPRESO_USE_WRAPPER_GPU_CUDA

#include "gpu/gpu_management.h"
#include "common_cuda_mgm.h"
#include "basis/utilities/cbmb_allocator.h"

#include <omp.h>
#include <complex>



namespace espreso {
namespace gpu {
namespace mgm {

    device current_device;

    gpu_wrapper_impl get_implementation()
    {
        return gpu_wrapper_impl::CUDA;
    }

    bool is_available()
    {
        int device_count;
        cudaError_t err = cudaGetDeviceCount(&device_count);
        return (err == cudaSuccess) && (device_count > 0);
    }

    device get_device_by_mpi(int mpi_rank, int mpi_size)
    {
        int device_count;
        CHECK(cudaGetDeviceCount(&device_count));

        int my_gpu_idx = gpu::mgm::_internal_get_local_gpu_idx(device_count);

        device dev = std::make_shared<_device>();
        dev->gpu_idx = my_gpu_idx;

        return dev;
    }

    void init_gpu(device & d)
    {
        CHECK(cudaSetDevice(d->gpu_idx));
        CHECK(cudaSetDeviceFlags(cudaDeviceScheduleYield));
        CHECK(cudaFree(nullptr));
        {
            cudaMemPool_t mempool;
            CHECK(cudaDeviceGetDefaultMemPool(&mempool, d->gpu_idx));

            int zero = 0;
            int one = 1;
            CHECK(cudaMemPoolSetAttribute(mempool, cudaMemPoolReuseFollowEventDependencies, &zero));
            CHECK(cudaMemPoolSetAttribute(mempool, cudaMemPoolReuseAllowOpportunistic, &one));
            CHECK(cudaMemPoolSetAttribute(mempool, cudaMemPoolReuseAllowInternalDependencies, &zero));
        }
        CHECK(cudaDeviceSynchronize());
    }

    void set_device(device & d)
    {
        current_device = d;
        #pragma omp parallel
        {
            CHECK(cudaSetDevice(d->gpu_idx));
        }
    }

    void queue_create(queue & q)
    {
        q = std::make_shared<_queue>();
        CHECK(cudaStreamCreate(&q->stream));
    }

    void queue_destroy(queue & q)
    {
        CHECK(cudaStreamDestroy(q->stream));
        q.reset();
    }

    void queue_async_barrier(const std::vector<queue> & waitfor, const std::vector<queue> & waitin)
    {
        // made mainly for 1:N or N:1 scenarios
        std::vector<cudaEvent_t> events(waitfor.size());
        for(size_t i = 0; i < waitfor.size(); i++) {
            CHECK(cudaEventCreate(&events[i]));
            CHECK(cudaEventRecord(events[i], waitfor[i]->stream));
        }
        for(size_t j = 0; j < waitin.size(); j++) {
            for(size_t k = 0; k < events.size(); k++) {
                CHECK(cudaStreamWaitEvent(waitin[j]->stream, events[k], 0));
            }
        }
        for(size_t k = 0; k < events.size(); k++) {
            CHECK(cudaEventDestroy(events[k]));
        }
    }

    void queue_wait(queue & q)
    {
        CHECK(cudaStreamSynchronize(q->stream));
    }

    void device_wait()
    {
        CHECK(cudaDeviceSynchronize());
    }

    size_t get_device_memory_capacity()
    {
        cudaDeviceProp props;
        int gpu_idx;
        CHECK(cudaGetDevice(&gpu_idx));
        CHECK(cudaGetDeviceProperties(&props, gpu_idx));
        return props.totalGlobalMem;
    }

    size_t get_device_memory_free()
    {
        size_t size_free;
        size_t size_total;
        CHECK(cudaMemGetInfo(&size_free, &size_total));
        return size_free;
    }

    size_t get_natural_pitch_align()
    {
        return 512;
    }

    void * memalloc_device(size_t num_bytes)
    {
        void * ptr;
        // CHECK(cudaMalloc(&ptr, num_bytes));
        CHECK(cudaDeviceSynchronize());
        CHECK(cudaMallocAsync(&ptr, num_bytes, 0));
        CHECK(cudaDeviceSynchronize());
        return ptr;
    }

    void memfree_device(void * ptr)
    {
        CHECK(cudaFree(ptr));
    }

    void memalloc_device_max(void * & memory, size_t & memory_size_B, size_t max_needed)
    {
        size_t keep_free_percent = 5;
        size_t size_free;
        size_t size_total;
        CHECK(cudaMemGetInfo(&size_free, &size_total));
        size_t can_allocate_max = ((100 - keep_free_percent) * size_free) / 100;
        memory_size_B = std::min(can_allocate_max, max_needed);
        CHECK(cudaMalloc(&memory, memory_size_B));
    }

    void * memalloc_hostpinned(size_t num_bytes)
    {
        void * ptr;
        CHECK(cudaMallocHost(&ptr, num_bytes));
        return ptr;
    }

    void memfree_hostpinned(void * ptr)
    {
        CHECK(cudaFreeHost(ptr));
    }

    void * memalloc_device_async(queue & q, size_t num_bytes, mempool * mp)
    {
        void * ptr = nullptr;
        if(mp == nullptr) {
            CHECK(cudaMallocAsync(&ptr, num_bytes, q->stream));
        } else {
            CHECK(cudaMallocFromPoolAsync(&ptr, num_bytes, (*mp)->mp, q->stream));
        }
        return ptr;
    }

    void memfree_device_async(queue & q, void * ptr)
    {
        CHECK(cudaFreeAsync(ptr, q->stream));
        CHECK(cudaStreamSynchronize(q->stream)); // workaround for the memory pool fragmentation and growing issue
    }

    void memalloc_device_async_mempool_grow(mempool * mp)
    {
        size_t threshold = std::numeric_limits<size_t>::max();
        if(mp == nullptr) {
            cudaMemPool_t mempool;
            CHECK(cudaDeviceGetDefaultMemPool(&mempool, current_device->gpu_idx));
            CHECK(cudaMemPoolSetAttribute(mempool, cudaMemPoolAttrReleaseThreshold, &threshold));
        } else {
            CHECK(cudaMemPoolSetAttribute((*mp)->mp, cudaMemPoolAttrReleaseThreshold, &threshold));
        }
    }

    void memalloc_device_async_mempool_shrink(mempool * mp)
    {
        size_t threshold = 0;
        if(mp == nullptr) {
            cudaMemPool_t mempool;
            CHECK(cudaDeviceGetDefaultMemPool(&mempool, current_device->gpu_idx));
            CHECK(cudaMemPoolSetAttribute(mempool, cudaMemPoolAttrReleaseThreshold, &threshold));
        } else {
            CHECK(cudaMemPoolSetAttribute((*mp)->mp, cudaMemPoolAttrReleaseThreshold, &threshold));
        }
    }

    void mempool_create(mempool & mp)
    {
        mp = std::make_shared<gpu::mgm::_mempool>();
        cudaMemPoolProps props{};
        props.allocType = cudaMemAllocationTypePinned;
        props.location.type = cudaMemLocationTypeDevice;
        props.location.id = current_device->gpu_idx;
        CHECK(cudaMemPoolCreate(&mp->mp, &props));
        int zero = 0;
        int one = 1;
        CHECK(cudaMemPoolSetAttribute(mp->mp, cudaMemPoolReuseFollowEventDependencies, &zero));
        CHECK(cudaMemPoolSetAttribute(mp->mp, cudaMemPoolReuseAllowOpportunistic, &one));
        CHECK(cudaMemPoolSetAttribute(mp->mp, cudaMemPoolReuseAllowInternalDependencies, &zero));
    }

    void mempool_destroy(mempool & mp)
    {
        CHECK(cudaMemPoolDestroy(mp->mp));
        mp.reset();
    }

    void submit_host_function(queue & q, const std::function<void(void)> & f)
    {
        std::function<void(void)> * func_ptr = new std::function<void(void)>(f);

        CHECK(cudaLaunchHostFunc(q->stream, [](void * arg){
            std::function<void(void)> * func_ptr = reinterpret_cast<std::function<void(void)>*>(arg);
            (*func_ptr)();
            delete func_ptr;
        }, func_ptr));
    }

    graph graph_create_capture(const std::function<void(queue&)> & f)
    {
        graph g = std::make_shared<_graph>();

        queue q_tmp;
        queue_create(q_tmp);
        CHECK(cudaStreamBeginCapture(q_tmp->stream, cudaStreamCaptureModeThreadLocal));
        q_tmp->is_capturing = true;
        f(q_tmp);
        q_tmp->is_capturing = false;
        CHECK(cudaStreamEndCapture(q_tmp->stream, &g->graph));
        queue_destroy(q_tmp);
        CHECK(cudaGraphInstantiateWithFlags(&g->graph_exec, g->graph, 0));

        return g;
    }

    void graph_update_recapture(graph & g, const std::function<void(queue&)> & f)
    {
        cudaGraph_t graph_new;
        queue q_tmp;
        queue_create(q_tmp);
        CHECK(cudaStreamBeginCapture(q_tmp->stream, cudaStreamCaptureModeThreadLocal));
        q_tmp->is_capturing = true;
        f(q_tmp);
        q_tmp->is_capturing = false;
        CHECK(cudaStreamEndCapture(q_tmp->stream, &graph_new));
        queue_destroy(q_tmp);
#if CUDART_VERSION < 12000
        cudaGraphNode_t error_node;
        cudaGraphExecUpdateResult result;
        CHECK(cudaGraphExecUpdate(g->graph_exec, graph_new, &error_node, &result));
        if(result != cudaGraphExecUpdateSuccess) {
            eslog::error("graph update failed: %d\n", result);
        }
#else
        cudaGraphExecUpdateResultInfo info;
        CHECK(cudaGraphExecUpdate(g->graph_exec, graph_new, &info));
        if(info.result != cudaGraphExecUpdateSuccess) {
            eslog::error("graph update failed: %d\n", info.result);
        }
#endif
        CHECK(cudaGraphDestroy(g->graph));
        std::swap(g->graph, graph_new);
    }

    void graph_destroy(graph & g)
    {
        CHECK(cudaGraphExecDestroy(g->graph_exec));
        CHECK(cudaGraphDestroy(g->graph));
        g.reset();
    }

    void graph_submit(queue & q, graph & g)
    {
        CHECK(cudaGraphLaunch(g->graph_exec, q->stream));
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
        CHECK(cudaMemcpyAsync(dst, src, size, cudaMemcpyDefault, q->stream));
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
        CHECK(cudaMemcpy2DAsync(output.vals, output.get_ld() * sizeof(T), input.vals, input.get_ld() * sizeof(T), input.ncols * sizeof(T), input.nrows, cudaMemcpyDefault, q->stream));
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
        CHECK(cudaMemcpy2DAsync(dst.vals, dst.ld * sizeof(T), src.vals, src.ld * sizeof(T), src.get_size_secdary() * sizeof(T), src.get_size_primary(), cudaMemcpyDefault, q->stream));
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
        CHECK(cudaMemsetAsync(ptr, val, num_bytes, q->stream));
    }

}
}
}

#include "gpu/gpu_management.inst.hpp"

#endif
#endif
