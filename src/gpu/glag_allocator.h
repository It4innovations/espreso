
#ifndef SRC_GPU_GLAG_ALLOCATOR_H_
#define SRC_GPU_GLAG_ALLOCATOR_H_

#include <mutex>
#include <condition_variable>
#include <vector>
#include <deque>

#include "gpu/gpu_management.h"



// allocator that decreases number of queues allowed to allocate as the memory utilization increases
// if allocation attempt occurs in a disallowed queues, the thread attempting the allocation is blocked until the queue is activated again when memory utilization drops

namespace espreso {

class gradually_limited_async_gpu_allocator_resource {
private:
    size_t mem_limit_hard = 0;
    int mem_limit_soft_percent_of_hard = 20;
    std::vector<gpu::mgm::queue> & queues;
    size_t nqueues;
    size_t curr_allowed_nqueues;
    size_t mem_alloced_persistent = 0;
    size_t mem_alloced_sum_of_max = 0;
    std::mutex mtx;
    std::unique_ptr<std::condition_variable[]> cvs;
    std::vector<bool> allowed_qids; // who is allowed to increase max_in_queue
    std::vector<size_t> curr_mem_per_queue_sync; // alloc - free, synchronous
    std::vector<std::deque<size_t>> max_in_queue; // all potential maxima in queue
    std::vector<size_t> qids_sorted_by_mem; // ascending
    std::vector<std::unordered_map<void*,size_t>> allocation_sizes; // pointer -> size map
    size_t nqueues_only_free = 0; // nqueues that have finished allocating but still have enqueued free
    std::vector<bool> only_free; // nqueues that have finished allocating but still have enqueued free
    gpu::mgm::mempool mempool_persistent; // persistent allocations from here, temporary from default. To avoid fragmentation of a single mempool
public:
    gradually_limited_async_gpu_allocator_resource(size_t mem_limit_hard_, int mem_limit_soft_percent_of_hard_, std::vector<gpu::mgm::queue> & queues_);
    gradually_limited_async_gpu_allocator_resource(const gradually_limited_async_gpu_allocator_resource &) = delete;
    gradually_limited_async_gpu_allocator_resource(gradually_limited_async_gpu_allocator_resource &&) = delete;
    gradually_limited_async_gpu_allocator_resource & operator=(gradually_limited_async_gpu_allocator_resource &) = delete;
    gradually_limited_async_gpu_allocator_resource && operator=(gradually_limited_async_gpu_allocator_resource &&) = delete;
    ~gradually_limited_async_gpu_allocator_resource();
public:
    void * alloc_temporary(size_t qid, size_t size) { return alloc_temporary_internal(qid, size, false); }
    void * alloc_persistent(size_t qid, size_t size) { return alloc_persistent_internal(qid, size, false); }
    void free_temporary(size_t qid, void * ptr) { free_temporary_internal(qid, ptr, 0, false); }
    void free_persistent(void * ptr) { free_persistent_internal(ptr, 0, false); }
    void alloc_temporary_fake(size_t qid, size_t size) { alloc_temporary_internal(qid, size, true); }
    void alloc_persistent_fake(size_t qid, size_t size) { alloc_persistent_internal(qid, size, true); }
    void free_temporary_fake(size_t qid, size_t size) { free_temporary_internal(qid, nullptr, size, true); }
    void free_persistent_fake(size_t size) { free_persistent_internal(nullptr, size, true); }
    void no_more_allocations_in_queue(size_t qid);
    void begin_usage(); // only for optimization, allow grow/shrink pools
    void end_usage();
private:
    size_t calc_allowed_nqueues();
    void * alloc_temporary_internal(size_t qid, size_t size, bool fake);
    void * alloc_persistent_internal(size_t qid, size_t size, bool fake);
    void free_temporary_internal(size_t qid, void * ptr, size_t size, bool fake);
    void free_persistent_internal(void * ptr, size_t size, bool fake);

};



}



#endif /* SRC_GPU_GLAG_ALLOCATOR_H_ */
