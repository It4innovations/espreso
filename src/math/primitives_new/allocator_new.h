
#ifndef SRC_MATH_PRIMITIVES_NEW_ALLOCATOR_NEW_H_
#define SRC_MATH_PRIMITIVES_NEW_ALLOCATOR_NEW_H_

#include "math/primitives_new/allocator_new_base.h"
#include "gpu/gpu_management.h"
#include "basis/utilities/cbmb_allocator.h"
#include "gpu/glag_allocator.h"



namespace espreso {



class AllocatorCPU_new : public Allocator_new
{
private:
    static constexpr size_t align = 64; // cache line alignment
    static AllocatorCPU_new singleton;
public:
    AllocatorCPU_new() {}
    virtual ~AllocatorCPU_new() {}
    void * alloc(size_t num_bytes) override
    {
        num_bytes = utils::round_up(num_bytes, align);
        return aligned_alloc(align, num_bytes);
    }
    void free(void * & ptr) override
    {
        ::free(ptr);
        ptr = nullptr;
    }
    bool is_data_accessible_cpu() override
    {
        return true;
    }
    bool is_data_accessible_gpu() override
    {
        return false;
    }
    size_t get_align() override
    {
        return align;
    }
public:
    static AllocatorCPU_new * get_singleton()
    {
        return &AllocatorCPU_new::singleton;
    }
};



class AllocatorGPU_new : public Allocator_new
{
private:
    static AllocatorGPU_new singleton;
public:
    AllocatorGPU_new() {}
    virtual ~AllocatorGPU_new() {}
    void * alloc(size_t num_bytes) override
    {
        return gpu::mgm::memalloc_device(num_bytes);
    }
    void free(void * & ptr) override
    {
        gpu::mgm::memfree_device(ptr);
        ptr = nullptr;
    }
    bool is_data_accessible_cpu() override
    {
        return false;
    }
    bool is_data_accessible_gpu() override
    {
        return true;
    }
    size_t get_align() override
    {
        return gpu::mgm::get_natural_pitch_align();
    }
public:
    static AllocatorGPU_new * get_singleton()
    {
        return &AllocatorGPU_new::singleton;
    }
};



class AllocatorGpuAsync_new : public Allocator_new
{
private:
    gpu::mgm::queue q;
public:
    AllocatorGpuAsync_new(gpu::mgm::queue q_) : q{q_} {}
    virtual ~AllocatorGpuAsync_new() {}
    void * alloc(size_t num_bytes) override
    {
        return gpu::mgm::memalloc_device_async(q, num_bytes);
    }
    void free(void * & ptr) override
    {
        gpu::mgm::memfree_device_async(q, ptr);
        ptr = nullptr;
    }
    bool is_data_accessible_cpu() override
    {
        return false;
    }
    bool is_data_accessible_gpu() override
    {
        return true;
    }
    size_t get_align() override
    {
        return gpu::mgm::get_natural_pitch_align();
    }
};



class AllocatorHostPinned_new : public Allocator_new
{
private:
    static AllocatorHostPinned_new singleton;
public:
    AllocatorHostPinned_new() {}
    virtual ~AllocatorHostPinned_new() {}
    void * alloc(size_t num_bytes) override
    {
        return gpu::mgm::memalloc_hostpinned(num_bytes);
    }
    void free(void * & ptr) override
    {
        gpu::mgm::memfree_hostpinned(ptr);
        ptr = nullptr;
    }
    bool is_data_accessible_cpu() override
    {
        return true;
    }
    bool is_data_accessible_gpu() override
    {
        return false;
    }
    size_t get_align() override
    {
        return 64;
    }
public:
    static AllocatorHostPinned_new * get_singleton()
    {
        return &AllocatorHostPinned_new::singleton;
    }
};



class AllocatorArena_new : public Allocator_new
{
private:
    Allocator_new * origin_ator;
    char * start_ptr = nullptr;
    size_t capacity = 0;
    size_t curr_used = 0;
    size_t align_B;
    bool is_set = false;
public:
    AllocatorArena_new(Allocator_new * origin_ator_) : origin_ator(origin_ator_)
    {
        align_B = origin_ator->get_align();
    }
    AllocatorArena_new(Allocator_new * origin_ator_, void * ptr_, size_t capacity_) : AllocatorArena_new(origin_ator_)
    {
        set(ptr_, capacity_);
    }
    virtual ~AllocatorArena_new() {}
    void set(void * ptr_, size_t capacity_)
    {
        if(is_set) eslog::error("arena allocator has already been set\n");
        if((uintptr_t)ptr_ % align_B != 0) eslog::error("arena buffer pointer must be a multiple of align\n");

        start_ptr = (char*)ptr_;
        capacity = capacity_;
        curr_used = 0;
        is_set = true;
    }
    void clear()
    {
        curr_used = 0;
    }
    void unset()
    {
        start_ptr = nullptr;
        is_set = false;
    }
    void * alloc(size_t num_bytes) override
    {
        if(!is_set) eslog::error("arena allocator has not been set yet\n");

        char * ptr = nullptr;
        if(num_bytes > 0)
        {
            ptr = start_ptr + curr_used;
            curr_used += num_bytes;
            if(curr_used > capacity) {
                eslog::error("arena allocator exceeded its capacity\n");
            }
            curr_used = utils::round_up(curr_used, align_B);
        }
        return ptr;
    }
    void free(void * & ptr) override
    {
        if(!is_set) eslog::error("arena allocator has not been set yet\n");

        ptr = nullptr;
    }
    bool is_data_accessible_cpu() override
    {
        return origin_ator->is_data_accessible_cpu();
    }
    bool is_data_accessible_gpu() override
    {
        return origin_ator->is_data_accessible_gpu();
    }
    size_t get_align() override
    {
        return align_B;
    }
    size_t get_capacity()
    {
        return capacity;
    }
    size_t get_remaining_capacity()
    {
        return utils::round_down(capacity - curr_used, align_B);
    }
    void * get_base_pointer() const
    {
        return start_ptr;
    }
    template<typename F>
    static void alloc_from_with_scope(Allocator_new * origin_ator, size_t num_bytes, F f)
    {
        void * ptr = origin_ator->alloc(num_bytes);
        {
            AllocatorArena_new ator(origin_ator, ptr, num_bytes);
            f(ator);
        }
        origin_ator->free(ptr);
    }
};



class AllocatorSinglePointer_new : public Allocator_new
{
private:
    Allocator_new * origin_ator;
    void * pointer = nullptr;
    size_t capacity = 0;
    size_t align_B;
    bool is_set = false;
public:
    AllocatorSinglePointer_new(Allocator_new * origin_ator_) : origin_ator(origin_ator_)
    {
        align_B = origin_ator->get_align();
    }
    AllocatorSinglePointer_new(Allocator_new * origin_ator_, void * ptr_, size_t capacity_) : AllocatorSinglePointer_new(origin_ator_)
    {
        set(ptr_, capacity_);
    }
    virtual ~AllocatorSinglePointer_new() {}
    void set(void * ptr_, size_t capacity_)
    {
        if(is_set) eslog::error("singlepointer allocator has already been set\n");
        if((uintptr_t)ptr_ % align_B != 0) eslog::error("singlepointer buffer pointer must be a multiple of align\n");

        pointer = ptr_;
        capacity = capacity_;
        is_set = true;
    }
    void unset()
    {
        pointer = nullptr;
        is_set = false;
    }
    void * alloc(size_t num_bytes) override
    {
        if(!is_set) eslog::error("singlepointer allocator has not been set yet\n");

        if(num_bytes > capacity) {
            eslog::error("singlepointer allocator exceeded its capacity (%zu > %zu)\n", num_bytes, capacity);
        }

        return pointer;
    }
    void free(void * & ptr) override
    {
        if(!is_set) eslog::error("singlepointer allocator has not been set yet\n");

        ptr = nullptr;
    }
    bool is_data_accessible_cpu() override
    {
        return origin_ator->is_data_accessible_cpu();
    }
    bool is_data_accessible_gpu() override
    {
        return origin_ator->is_data_accessible_gpu();
    }
    size_t get_align() override
    {
        return align_B;
    }
    void * get_pointer()
    {
        return pointer;
    }
    size_t get_capacity()
    {
        return capacity;
    }
public:
    template<typename F>
    static void alloc_from_with_scope(Allocator_new * origin_ator, size_t num_bytes, F f)
    {
        void * ptr = origin_ator->alloc(num_bytes);
        {
            AllocatorSinglePointer_new ator(origin_ator, ptr, num_bytes);
            f(ator);
        }
        origin_ator->free(ptr);
    }
};



class AllocatorWrapper_new : public Allocator_new
{
private:
    Allocator_new * wrapped_ator = nullptr;
    size_t align = 0;
    bool data_accessible_cpu = false;
    bool data_accessible_gpu = false;
    bool initialized = false;
public:
    AllocatorWrapper_new() {}
    virtual ~AllocatorWrapper_new() {}
    void set_wrapper(Allocator_new * wrapped_ator_)
    {
        if(wrapped_ator != nullptr) eslog::error("wrapper already contains an inner allocator\n");

        wrapped_ator = wrapped_ator_;

        if(!initialized) {
            // if setting for the first time, set the internal properties
            align = wrapped_ator->get_align();
            data_accessible_cpu = wrapped_ator->is_data_accessible_cpu();
            data_accessible_gpu = wrapped_ator->is_data_accessible_gpu();

            initialized = true;
        }

        if(wrapped_ator->get_align() != align) eslog::error("allocator is not compatible (align)\n");
        if(wrapped_ator->is_data_accessible_cpu() != data_accessible_cpu) eslog::error("allocator is not compatible (data_accessible_cpu)\n");
        if(wrapped_ator->is_data_accessible_gpu() != data_accessible_gpu) eslog::error("allocator is not compatible (data_accessible_gpu)\n");
    }
    void unset_wrapper()
    {
        if(wrapped_ator == nullptr) eslog::error("wrapper does not contain an inner allocator\n");

        wrapped_ator = nullptr;
    }
    void * alloc(size_t num_bytes) override
    {
        if(wrapped_ator == nullptr) eslog::error("wrapped_ator is not set\n");

        return wrapped_ator->alloc(num_bytes);
    }
    void free(void * & ptr) override
    {
        if(ptr == nullptr) return;

        if(wrapped_ator == nullptr) eslog::error("wrapped_ator is not set\n");

        wrapped_ator->free(ptr);
    }
    bool is_data_accessible_cpu() override
    {
        if(!initialized) eslog::error("wrapper allocator is not initialized\n");

        return data_accessible_cpu;
    }
    bool is_data_accessible_gpu() override
    {
        if(!initialized) eslog::error("wrapper allocator is not initialized\n");

        return data_accessible_gpu;
    }
    size_t get_align() override
    {
        if(!initialized) eslog::error("wrapper allocator is not initialized\n");

        return align;
    }
};



class AllocatorCBMB_new : public Allocator_new
{
private:
    Allocator_new * origin_ator;
    size_t align_B;
public:
    cbmba_resource resource;
public:
    AllocatorCBMB_new(Allocator_new * origin_ator_, void * memory, size_t capacity) :  origin_ator(origin_ator_), resource(memory, capacity)
    {
        align_B = origin_ator->get_align();
    }
    AllocatorCBMB_new(const AllocatorCBMB_new & other) = delete;
    AllocatorCBMB_new(AllocatorCBMB_new && other) = delete;
    AllocatorCBMB_new & operator=(const AllocatorCBMB_new & other) = delete;
    AllocatorCBMB_new & operator=(AllocatorCBMB_new && other) = delete;
    virtual ~AllocatorCBMB_new() {}
    void * alloc(size_t num_bytes) override
    {
        return resource.allocate(num_bytes, align_B);
    }
    void free(void * & ptr) override
    {
        resource.deallocate(ptr);
        ptr = nullptr;
    }
    bool is_data_accessible_cpu() override
    {
        return origin_ator->is_data_accessible_cpu();
    }
    bool is_data_accessible_gpu() override
    {
        return origin_ator->is_data_accessible_gpu();
    }
    size_t get_align() override
    {
        return align_B;
    }
};



class AllocatorGLAGtemporary_new : public Allocator_new
{
private:
    gradually_limited_async_gpu_allocator_resource & glag_res;
    int queue_idx;
public:
    AllocatorGLAGtemporary_new(gradually_limited_async_gpu_allocator_resource & glag_res_, int queue_idx_)
        : glag_res(glag_res_)
        , queue_idx(queue_idx_)
    {
    }
    AllocatorGLAGtemporary_new(const AllocatorGLAGtemporary_new & other) = delete;
    AllocatorGLAGtemporary_new(AllocatorGLAGtemporary_new && other) = delete;
    AllocatorGLAGtemporary_new & operator=(const AllocatorGLAGtemporary_new & other) = delete;
    AllocatorGLAGtemporary_new & operator=(AllocatorGLAGtemporary_new && other) = delete;
    virtual ~AllocatorGLAGtemporary_new() {}
    void * alloc(size_t num_bytes) override
    {
        return glag_res.alloc_temporary(queue_idx, num_bytes);
    }
    void free(void * & ptr) override
    {
        glag_res.free_temporary(queue_idx, ptr);
        ptr = nullptr;
    }
    void fake_alloc(size_t num_bytes) override
    {
        glag_res.alloc_temporary_fake(queue_idx, num_bytes);
    }
    void fake_free(size_t num_bytes) override
    {
        glag_res.free_temporary_fake(queue_idx, num_bytes);
    }
    bool is_data_accessible_cpu() override
    {
        return false;
    }
    bool is_data_accessible_gpu() override
    {
        return true;
    }
    size_t get_align() override
    {
        return gpu::mgm::get_natural_pitch_align();
    }
    void no_more_allocs()
    {
        glag_res.no_more_allocations_in_queue(queue_idx);
    }
};



class AllocatorGLAGpersistent_new : public Allocator_new
{
private:
    gradually_limited_async_gpu_allocator_resource & glag_res;
    int queue_idx;
public:
    AllocatorGLAGpersistent_new(gradually_limited_async_gpu_allocator_resource & glag_res_, int queue_idx_)
        : glag_res(glag_res_)
        , queue_idx(queue_idx_)
    {
    }
    AllocatorGLAGpersistent_new(const AllocatorGLAGpersistent_new & other) = delete;
    AllocatorGLAGpersistent_new(AllocatorGLAGpersistent_new && other) = delete;
    AllocatorGLAGpersistent_new & operator=(const AllocatorGLAGpersistent_new & other) = delete;
    AllocatorGLAGpersistent_new & operator=(AllocatorGLAGpersistent_new && other) = delete;
    virtual ~AllocatorGLAGpersistent_new() {}
    void * alloc(size_t num_bytes) override
    {
        return glag_res.alloc_persistent(queue_idx, num_bytes);
    }
    void free(void * & ptr) override
    {
        glag_res.free_persistent(ptr);
        ptr = nullptr;
    }
    void fake_alloc(size_t num_bytes) override
    {
        glag_res.alloc_persistent_fake(queue_idx, num_bytes);
    }
    void fake_free(size_t num_bytes) override
    {
        glag_res.free_persistent_fake(num_bytes);
    }
    bool is_data_accessible_cpu() override
    {
        return false;
    }
    bool is_data_accessible_gpu() override
    {
        return true;
    }
    size_t get_align() override
    {
        return gpu::mgm::get_natural_pitch_align();
    }
};



template<typename F>
void allocators_tmp_perform_scope(AllocatorSinglePointer_new * ator_tmp_perform, size_t wss_tmp_perform_linear, size_t wss_tmp_perform_overlap, F f)
{
    AllocatorArena_new ator_tmp_perform_arena(ator_tmp_perform, ator_tmp_perform->get_pointer(), ator_tmp_perform->get_capacity());

    void * ws_tmp_perform_linear = ator_tmp_perform_arena.alloc(wss_tmp_perform_linear);
    void * ws_tmp_perform_overlap = ator_tmp_perform_arena.alloc(wss_tmp_perform_overlap);

    AllocatorArena_new ator_tmp_perform_linear(&ator_tmp_perform_arena, ws_tmp_perform_linear, wss_tmp_perform_linear);
    AllocatorSinglePointer_new ator_tmp_perform_overlap(&ator_tmp_perform_arena, ws_tmp_perform_overlap, wss_tmp_perform_overlap);

    f(ator_tmp_perform_linear, ator_tmp_perform_overlap);

    ator_tmp_perform_arena.free(ws_tmp_perform_linear);
    ator_tmp_perform_arena.free(ws_tmp_perform_overlap);

    // usage:
    // allocators_tmp_perform_scope(ator_tmp_perform, wss_tmp_perform_linear, wss_tmp_perform_overlap,
    //   [&](AllocatorArena_new & ator_tmp_perform_linear, AllocatorSinglePointer_new & ator_tmp_perform_overlap){
    //     code
    // });
}



inline std::vector<AllocatorSinglePointer_new> allocator_split_uniform(Allocator_new * origin_ator, void * ptr, size_t size, size_t ator_count)
{
    std::vector<AllocatorSinglePointer_new> ret;
    ret.reserve(ator_count);
    size_t size_each = utils::round_down(size / ator_count, origin_ator->get_align());
    for(size_t i = 0; i < ator_count; i++) {
        void * curr_ptr = ptr;
        ptr = utils::pointer_advance(ptr, size_each);
        ret.emplace_back(origin_ator, curr_ptr, size_each);
    }
    return ret;
}



}



#endif /* SRC_MATH_PRIMITIVES_NEW_ALLOCATOR_NEW_H_ */
