
#include "gpu/glag_allocator.h"



#include <thread>
#include <chrono>
#include <limits>



namespace espreso {



gradually_limited_async_gpu_allocator_resource::gradually_limited_async_gpu_allocator_resource(size_t mem_limit_hard_, int mem_limit_soft_percent_of_hard_, std::vector<gpu::mgm::queue> & queues_)
    : mem_limit_hard(mem_limit_hard_)
    , mem_limit_soft_percent_of_hard(mem_limit_soft_percent_of_hard_)
    , queues(queues_)
{
    nqueues = queues.size();
    curr_allowed_nqueues = nqueues;

    cvs = std::make_unique<std::condition_variable[]>(nqueues);
    allowed_qids.resize(nqueues, true);
    curr_mem_per_queue_sync.resize(nqueues, 0);
    max_in_queue.resize(nqueues);
    qids_sorted_by_mem.resize(nqueues);
    allocation_sizes.resize(nqueues);
    only_free.resize(nqueues, false);

    for(auto & deq : max_in_queue) deq.push_back(0);
    for(size_t i = 0; i < nqueues; i++) qids_sorted_by_mem[i] = i;

    gpu::mgm::mempool_create(mempool_persistent);
}



gradually_limited_async_gpu_allocator_resource::~gradually_limited_async_gpu_allocator_resource()
{
    gpu::mgm::mempool_destroy(mempool_persistent);
}





void gradually_limited_async_gpu_allocator_resource::no_more_allocations_in_queue(size_t qid)
{
    if(curr_mem_per_queue_sync[qid] != 0) {
        eslog::error("glag_allocator: nomore, must have 0 memory\n");
    }
    if(only_free[qid]) {
        eslog::error("glag_allocator: nomore, this queue is already in only free state");
    }

    size_t qid_to_enable = std::numeric_limits<size_t>::max();
    {
        std::unique_lock<std::mutex> lock(mtx);

        only_free[qid] = true;
        nqueues_only_free++;
        
        bool replace_active_queue = allowed_qids[qid];
        if(replace_active_queue) {
            allowed_qids[qid] = false;

            for(size_t i = 0; i < nqueues; i++) {
                size_t that_qid = qids_sorted_by_mem[nqueues - i - 1];
                if(!allowed_qids[that_qid] && !only_free[that_qid]) {
                    allowed_qids[that_qid] = true;
                    qid_to_enable = that_qid;
                    break;
                }
            }

            if(qid_to_enable != std::numeric_limits<size_t>::max()) {
                allowed_qids[qid_to_enable] = true;
            }
        }
    }

    if(qid_to_enable != std::numeric_limits<size_t>::max()) {
        cvs[qid_to_enable].notify_all();
    }

    gpu::mgm::submit_host_function(queues[qid], [&](){
        size_t qid_to_enable = std::numeric_limits<size_t>::max();
        {
            std::unique_lock<std::mutex> lock(mtx);

            nqueues_only_free--;

            bool enable_one_queue = ((nqueues_only_free == 0) && (curr_allowed_nqueues == 0));
            if(enable_one_queue) {
                for(size_t i = 0; i < nqueues; i++) {
                    size_t that_qid = qids_sorted_by_mem[nqueues - i - 1];
                    if(!allowed_qids[that_qid] && !only_free[that_qid]) {
                        allowed_qids[that_qid] = true;
                        qid_to_enable = that_qid;
                        break;
                    }
                }

                if(qid_to_enable != std::numeric_limits<size_t>::max()) {
                    allowed_qids[qid_to_enable] = true;
                }
            }
        }

        if(qid_to_enable != std::numeric_limits<size_t>::max()) {
            cvs[qid_to_enable].notify_all();
        }
    });
}





size_t gradually_limited_async_gpu_allocator_resource::calc_allowed_nqueues()
{
    if(mem_alloced_persistent >= mem_limit_hard) {
        if(mem_alloced_sum_of_max == 0) {
            return nqueues;
        }
        if(nqueues_only_free == 0) {
            return 1;
        } else {
            return 0;
        }
    }
    size_t mem_limit_hard_actual = mem_limit_hard - mem_alloced_persistent;
    size_t mem_limit_soft_actual = (mem_limit_hard_actual * mem_limit_soft_percent_of_hard) / 100;
    if(mem_alloced_sum_of_max <= mem_limit_soft_actual) {
        return nqueues;
    }
    size_t diff_soft_hard_limit = mem_limit_hard_actual - mem_limit_soft_actual;
    size_t mem_over_soft = mem_alloced_sum_of_max - mem_limit_soft_actual;
    if(mem_over_soft >= diff_soft_hard_limit) {
        if(nqueues_only_free == 0) {
            return 1;
        } else {
            return 0;
        }
    }
    double over_fill_ratio = (double)mem_over_soft / diff_soft_hard_limit;
    double over_free_ratio = 1 - over_fill_ratio;
    double allow_nqueues_double = over_free_ratio * nqueues;
    size_t allow_nqueues = (size_t)allow_nqueues_double;
    if(nqueues_only_free == 0) {
        allow_nqueues = std::max(size_t{1}, allow_nqueues);
    }
    return allow_nqueues;
}





void gradually_limited_async_gpu_allocator_resource::begin_usage()
{
    gpu::mgm::memalloc_device_async_mempool_grow(nullptr);
    gpu::mgm::memalloc_device_async_mempool_grow(&mempool_persistent);
}





void gradually_limited_async_gpu_allocator_resource::end_usage()
{
    gpu::mgm::memalloc_device_async_mempool_shrink(nullptr);
    gpu::mgm::memalloc_device_async_mempool_shrink(&mempool_persistent);
}





void * gradually_limited_async_gpu_allocator_resource::alloc_temporary_internal(size_t qid, size_t size, bool fake)
{
    {
        std::unique_lock<std::mutex> lock(mtx);

        if(only_free[qid]) {
            eslog::error("trying to alloc in queue %d marked as only_free\n", qid);
        }

        curr_mem_per_queue_sync[qid] += size;

        size_t orig_max_in_queue = max_in_queue[qid][0];

        max_in_queue[qid].push_back(curr_mem_per_queue_sync[qid]);
        while(max_in_queue[qid].size() > 1) {
            auto curr = max_in_queue[qid].end() - 1;
            auto prev = curr - 1;
            if(*curr > *prev) {
                max_in_queue[qid].erase(prev);
            } else {
                break;
            }
        }

        size_t curr_max_in_queue = max_in_queue[qid][0];
        size_t delta_max_in_queue = curr_max_in_queue - orig_max_in_queue;

        if(delta_max_in_queue > 0) {
            for(size_t i = 1; i < nqueues; i++) {
                if(max_in_queue[qids_sorted_by_mem[i-1]][0] > max_in_queue[qids_sorted_by_mem[i]][0]) {
                    std::swap(qids_sorted_by_mem[i-1], qids_sorted_by_mem[i]);
                }
            }

            cvs[qid].wait(lock, [&](){
                return allowed_qids[qid];
            });

            mem_alloced_sum_of_max += delta_max_in_queue;

            size_t new_allowed_nqueues = calc_allowed_nqueues();
            if(curr_allowed_nqueues > new_allowed_nqueues) {
                size_t nqueues_to_deactivate = curr_allowed_nqueues - new_allowed_nqueues;
                for(size_t i = 0; (nqueues_to_deactivate > 0) && (i < nqueues); i++) {
                    size_t that_qid = qids_sorted_by_mem[i];
                    if(allowed_qids[that_qid]) {
                        allowed_qids[that_qid] = false;
                        nqueues_to_deactivate--;
                    }
                }
                curr_allowed_nqueues = new_allowed_nqueues;
            }
        }
    }

    void * ptr = nullptr;
    if(!fake) {
        ptr = gpu::mgm::memalloc_device_async(queues[qid], size, nullptr);
    }

    if(!fake) {
        std::lock_guard<std::mutex> lock(mtx);
        allocation_sizes[qid].insert({ptr,size});
    }

    return ptr;
}





void * gradually_limited_async_gpu_allocator_resource::alloc_persistent_internal(size_t qid, size_t size, bool fake)
{
    {
        std::unique_lock<std::mutex> lock(mtx);

        if(only_free[qid]) {
            eslog::error("trying to alloc in queue %d marked as only_free\n", qid);
        }

        cvs[qid].wait(lock, [&](){
            return allowed_qids[qid];
        });

        mem_alloced_persistent += size;

        size_t new_allowed_nqueues = calc_allowed_nqueues();
        if(curr_allowed_nqueues > new_allowed_nqueues) {
            size_t nqueues_to_deactivate = curr_allowed_nqueues - new_allowed_nqueues;
            for(size_t i = 0; (nqueues_to_deactivate > 0) && (i < nqueues); i++) {
                size_t that_qid = qids_sorted_by_mem[i];
                if(allowed_qids[that_qid]) {
                    allowed_qids[that_qid] = false;
                    nqueues_to_deactivate--;
                }
            }
            curr_allowed_nqueues = new_allowed_nqueues;
        }
    }

    void * ptr = nullptr;
    if(!fake) {
        ptr = gpu::mgm::memalloc_device_async(queues[qid], size, &mempool_persistent);
    }

    return ptr;
}





void gradually_limited_async_gpu_allocator_resource::free_temporary_internal(size_t qid, void * ptr, size_t size, bool fake)
{
    if(ptr == nullptr && size == 0) {
        return;
    }

    size_t old_mem_in_queue;
    size_t new_mem_in_queue;
    {
        std::unique_lock<std::mutex> lock(mtx);

        if(!fake) {
            auto it_size = allocation_sizes[qid].find(ptr);
            if(it_size == allocation_sizes[qid].end()) {
                eslog::error("glag_allocator: wrong pointer passed to free\n");
            }
            size = it_size->second;
            allocation_sizes[qid].erase(it_size);
        }

        old_mem_in_queue = curr_mem_per_queue_sync[qid];
        curr_mem_per_queue_sync[qid] -= size;
        new_mem_in_queue = curr_mem_per_queue_sync[qid];
    }

    if(!fake) {
        gpu::mgm::memfree_device_async(queues[qid], ptr);
    }

    gpu::mgm::submit_host_function(queues[qid], [&,qid,old_mem_in_queue,new_mem_in_queue](){
        std::vector<size_t> to_notify;

        {
            std::unique_lock<std::mutex> lock(mtx);

            size_t old_max = max_in_queue[qid][0];
            if(old_max != old_mem_in_queue) {
                return;
            }

            max_in_queue[qid][0] = new_mem_in_queue;
            if((max_in_queue[qid].size() > 1) && (max_in_queue[qid][0] < max_in_queue[qid][1])) {
                max_in_queue[qid].pop_front();
            }

            size_t new_max = max_in_queue[qid][0];
            size_t delta_max = old_max - new_max;

            if(delta_max > 0) {
                for(size_t i = nqueues - 1; i > 0; i--) {
                    if(max_in_queue[qids_sorted_by_mem[i-1]][0] > max_in_queue[qids_sorted_by_mem[i]][0]) {
                        std::swap(qids_sorted_by_mem[i-1], qids_sorted_by_mem[i]);
                    }
                }

                mem_alloced_sum_of_max -= delta_max;

                size_t new_allowed_nqueues = calc_allowed_nqueues();
                if(new_allowed_nqueues > curr_allowed_nqueues) {
                    size_t nqueues_to_activate = new_allowed_nqueues - curr_allowed_nqueues;
                    to_notify.reserve(nqueues_to_activate);
                    for(size_t i = 0; (nqueues_to_activate > 0) && (i < nqueues); i++) {
                        size_t that_qid = qids_sorted_by_mem[nqueues - i - 1];
                        if(!allowed_qids[that_qid] && !only_free[that_qid]) {
                            allowed_qids[that_qid] = true;
                            nqueues_to_activate--;
                            to_notify.push_back(that_qid);
                        }
                    }
                    curr_allowed_nqueues = new_allowed_nqueues;
                }
            }
        }

        for(size_t i = 0; i < to_notify.size(); i++) {
            size_t that_qid = to_notify[i];
            if(i != 0) {
                std::this_thread::sleep_for(std::chrono::milliseconds(1));
            }
            cvs[that_qid].notify_all();
        }
    });
}





void gradually_limited_async_gpu_allocator_resource::free_persistent_internal(void * ptr, size_t size, bool fake)
{
    if(ptr == nullptr && size == 0) {
        return;
    }

    if(!fake) {
        gpu::mgm::memfree_device(ptr);
    }
}



}

