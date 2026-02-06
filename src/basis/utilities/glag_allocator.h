
#ifndef SRC_BASIS_UTILITIES_GLAG_ALLOCATOR_H_
#define SRC_BASIS_UTILITIES_GLAG_ALLOCATOR_H_

#include <mutex>
#include <condition_variable>
#include <vector>
#include <deque>
#include <thread>
#include <chrono>

#include "gpu/gpu_management.h"



// allocator that decreases number of queues allowed to allocate as the memory utilization increases
// if allocation attempt occurs in a disallowed queues, the thread attempting the allocation is blocked until the queue is activated again when memory utilization drops

namespace espreso {

class gradually_limited_async_gpu_allocator_resource {
private:
    size_t mem_limit_hard = 0;
    int mem_limit_soft_percent_of_hard = 20;
    std::vector<gpu::mgm::queue> & queues;
    int nqueues;
    int curr_allowed_nqueues;
    size_t mem_alloced_persistent = 0;
    size_t mem_alloced_sum_of_max = 0;
    std::mutex mtx;
    std::unique_ptr<std::condition_variable[]> cvs;
    std::vector<bool> allowed_qids; // who is allowed to increase max_in_queue
    std::vector<size_t> curr_mem_per_queue_sync; // alloc - free, synchronous
    std::vector<std::deque<size_t>> max_in_queue; // all potential maxima in queue
    std::vector<size_t> qids_sorted_by_mem; // ascending
    std::vector<std::unordered_map<void*,size_t>> allocation_sizes; // pointer -> size map
    int nqueues_only_free = 0; // nqueues that have finished allocating but still have enqueued free
    std::vector<bool> only_free; // nqueues that have finished allocating but still have enqueued free
public:
    gradually_limited_async_gpu_allocator_resource(size_t mem_limit_hard_, double mem_limit_soft_percent_of_hard_, std::vector<gpu::mgm::queue> & queues_)
        : mem_limit_hard(mem_limit_hard_)
        , mem_limit_soft_percent_of_hard(mem_limit_soft_percent_of_hard_)
        , queues(queues_)
    {
        int nqueues = queues.size();
        curr_allowed_nqueues = nqueues;

        cvs = std::make_unique<std::condition_variable[]>(nqueues);
        allowed_qids.resize(nqueues, true);
        curr_mem_per_queue_sync.resize(nqueues, 0);
        max_in_queue.resize(nqueues);
        qids_sorted_by_mem.resize(nqueues);
        allocation_sizes.resize(nqueues);
        only_free.resize(nqueues, false);

        for(auto & deq : max_in_queue) deq.push_back(0);
        for(int i = 0; i < nqueues; i++) qids_sorted_by_mem[i] = i;
    }
    gradually_limited_async_gpu_allocator_resource(const gradually_limited_async_gpu_allocator_resource &) = delete;
    gradually_limited_async_gpu_allocator_resource(gradually_limited_async_gpu_allocator_resource &&) = delete;
    gradually_limited_async_gpu_allocator_resource & operator=(gradually_limited_async_gpu_allocator_resource &) = delete;
    gradually_limited_async_gpu_allocator_resource && operator=(gradually_limited_async_gpu_allocator_resource &&) = delete;
    ~gradually_limited_async_gpu_allocator_resource() = default;
public:
    void * alloc_temporary(int qid, size_t size)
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
            for(int i = 1; i < nqueues; i++) {
                if(max_in_queue[qids_sorted_by_mem[i-1]][0] > max_in_queue[qids_sorted_by_mem[i]][0]) {
                    std::swap(qids_sorted_by_mem[i-1], qids_sorted_by_mem[i]);
                }
            }

            cvs[qid].wait(lock, [&](){
                return allowed_qids[qid];
            });

            mem_alloced_sum_of_max += delta_max_in_queue;

            int new_allowed_nqueues = calc_allowed_nqueues();
            if(curr_allowed_nqueues > new_allowed_nqueues) {
                int nqueues_to_deactivate = curr_allowed_nqueues - new_allowed_nqueues;
                for(int i = 0; (nqueues_to_deactivate > 0) && (i < nqueues); i++) {
                    int that_qid = qids_sorted_by_mem[i];
                    if(allowed_qids[that_qid]) {
                        allowed_qids[that_qid] = false;
                        nqueues_to_deactivate--;
                    }
                }
                curr_allowed_nqueues = new_allowed_nqueues;
            }
        }

        void * ptr = gpu::mgm::memalloc_device_async(queues[qid], size);

        allocation_sizes[qid].insert({ptr,size});

        return ptr;
    }
    void * alloc_persistent(int qid, size_t size)
    {
        std::unique_lock<std::mutex> lock(mtx);

        if(only_free[qid]) {
            eslog::error("trying to alloc in queue %d marked as only_free\n", qid);
        }

        cvs[qid].wait(lock, [&](){
            return allowed_qids[qid];
        });

        mem_alloced_persistent += size;

        int new_allowed_nqueues = calc_allowed_nqueues();
        if(curr_allowed_nqueues > new_allowed_nqueues) {
            int nqueues_to_deactivate = curr_allowed_nqueues - new_allowed_nqueues;
            for(int i = 0; (nqueues_to_deactivate > 0) && (i < nqueues); i++) {
                int that_qid = qids_sorted_by_mem[i];
                if(allowed_qids[that_qid]) {
                    allowed_qids[that_qid] = false;
                    nqueues_to_deactivate--;
                }
            }
            curr_allowed_nqueues = new_allowed_nqueues;
        }

        void * ptr = gpu::mgm::memalloc_device_async(queues[qid], size);

        return ptr;
    }
    void free_temporary(int qid, void * ptr)
    {
        size_t old_mem_in_queue;
        size_t new_mem_in_queue;
        {
            std::unique_lock<std::mutex> lock(mtx);

            auto it_size = allocation_sizes[qid].find(ptr);
            if(it_size == allocation_sizes[qid].end()) {
                eslog::error("glag_allocator: wrong pointer passed to free\n");
            }
            size_t size = it_size->second;

            old_mem_in_queue = curr_mem_per_queue_sync[qid];
            curr_mem_per_queue_sync[qid] -= size;
            new_mem_in_queue = curr_mem_per_queue_sync[qid];
        }

        gpu::mgm::submit_host_function(queues[qid], [&,qid,old_mem_in_queue,new_mem_in_queue](){
            if(max_in_queue[qid][0] == old_mem_in_queue) {
                std::vector<int> to_notify;

                {
                    std::unique_lock<std::mutex> lock(mtx);

                    int old_max = max_in_queue[qid][0];

                    max_in_queue[qid][0] = new_mem_in_queue;
                    if((max_in_queue[qid].size() > 1) && (max_in_queue[qid][0] < max_in_queue[qid][1])) {
                        max_in_queue[qid].pop_front();
                    }

                    int new_max = max_in_queue[qid][0];
                    int delta_max = old_max - new_max;

                    if(delta_max > 0) {
                        for(int i = nqueues - 1; i > 0; i--) {
                            if(max_in_queue[qids_sorted_by_mem[i-1]][0] > max_in_queue[qids_sorted_by_mem[i]][0]) {
                                std::swap(qids_sorted_by_mem[i-1], qids_sorted_by_mem[i]);
                            }
                        }

                        mem_alloced_sum_of_max -= delta_max;

                        int new_allowed_nqueues = calc_allowed_nqueues();
                        if(new_allowed_nqueues > curr_allowed_nqueues) {
                            int nqueues_to_activate = new_allowed_nqueues - curr_allowed_nqueues;
                            to_notify.reserve(nqueues_to_activate);
                            for(int i = 0; (nqueues_to_activate > 0) && (i < nqueues); i++) {
                                int that_qid = qids_sorted_by_mem[nqueues - i - 1];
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
                    int that_qid = to_notify[i];
                    if(i != 0) {
                        std::this_thread::sleep_for(std::chrono::milliseconds(1));
                    }
                    cvs[that_qid].notify_all();
                }
            }
        });
    }
    void free_persistent(void * ptr)
    {
        gpu::mgm::memfree_device(ptr);
    }
    void no_more_allocations_in_queue(int qid)
    {
        if(curr_mem_per_queue_sync[qid] != 0) {
            eslog::error("glag_allocator: nomore, must have 0 memory\n");
        }
        if(only_free[qid]) {
            eslog::error("glag_allocator: nomore, this queue is already in only free state");
        }

        int qid_to_enable = -1;
        {
            std::unique_lock<std::mutex> lock(mtx);

            only_free[qid] = true;
            nqueues_only_free++;
            
            bool replace_active_queue = allowed_qids[qid];
            if(replace_active_queue) {
                allowed_qids[qid] = false;

                for(int i = 0; i < nqueues; i++) {
                    int that_qid = qids_sorted_by_mem[nqueues - i - 1];
                    if(!allowed_qids[that_qid] && !only_free[that_qid]) {
                        allowed_qids[that_qid] = true;
                        qid_to_enable = that_qid;
                        break;
                    }
                }

                if(qid_to_enable >= 0) {
                    allowed_qids[qid_to_enable] = true;
                }
            }
        }

        if(qid_to_enable >= 0) {
            cvs[qid_to_enable].notify_all();
        }

        gpu::mgm::submit_host_function(queues[qid], [&,qid](){
            int qid_to_enable = -1;
            {
                std::unique_lock<std::mutex> lock(mtx);

                nqueues_only_free--;

                bool enable_one_queue = ((nqueues_only_free == 0) && (curr_allowed_nqueues == 0));
                if(enable_one_queue) {
                    for(int i = 0; i < nqueues; i++) {
                        int that_qid = qids_sorted_by_mem[nqueues - i - 1];
                        if(!allowed_qids[that_qid] && !only_free[that_qid]) {
                            allowed_qids[that_qid] = true;
                            qid_to_enable = that_qid;
                            break;
                        }
                    }

                    if(qid_to_enable >= 0) {
                        allowed_qids[qid_to_enable] = true;
                    }
                }
            }

            if(qid_to_enable >= 0) {
                cvs[qid_to_enable].notify_all();
            }
        });
    }
private:
    int calc_allowed_nqueues()
    {
        size_t mem_limit_hard_actual = mem_limit_hard - mem_alloced_persistent;
        size_t mem_limit_soft_actual = (mem_limit_hard_actual * mem_limit_soft_percent_of_hard) / 100;
        if(mem_alloced_sum_of_max < mem_limit_soft_actual) {
            return nqueues;
        }
        size_t mem_over_soft = mem_alloced_sum_of_max - mem_limit_soft_actual;
        double over_fill_ratio = (double)mem_over_soft / mem_limit_hard_actual;
        double over_free_ratio = 1 - over_fill_ratio;
        double allow_nqueues_double = over_free_ratio * nqueues;
        int allow_nqueues = (int)allow_nqueues_double;
        if(nqueues_only_free == 0) {
            allow_nqueues = std::max(1, allow_nqueues);
        } else {
            allow_nqueues = std::max(0, allow_nqueues);
        }
        return allow_nqueues;
    }
};



}



#endif /* SRC_BASIS_UTILITIES_GLAG_ALLOCATOR_H_ */
