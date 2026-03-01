
#ifndef SRC_GPU_BLAG_ALLOCATOR_H_
#define SRC_GPU_BLAG_ALLOCATOR_H_

#include <mutex>
#include <condition_variable>
#include <vector>
#include <deque>

#include "gpu/gpu_management.h"


// don't use, does not work on nvidia (others not tested)
// 40GiB capacity: alloc(25GiB), free, alloc(30GiB), free
// memory reuse does not work there fully


namespace espreso {

class blocking_limited_async_gpu_allocator_resource {
private:
    size_t mem_limit = 0;
    std::vector<gpu::mgm::queue> & queues;
    size_t nqueues;
    size_t mem_alloced_sum_of_max = 0;
    std::deque<size_t> waiting_qids;
    std::mutex mtx;
    std::unique_ptr<std::condition_variable[]> cvs;
    std::vector<std::deque<size_t>> alloc_sizes;
    std::vector<size_t> max_in_queue;
    std::vector<char> states; // must flip/flop between alloc and free. fuck you std::vector<bool>
    volatile size_t curr = 0;
public:
    blocking_limited_async_gpu_allocator_resource(size_t mem_limit_, std::vector<gpu::mgm::queue> & queues_)
        : mem_limit{mem_limit_}
        , queues{queues_}
    {
        nqueues = queues.size();
        cvs = std::make_unique<std::condition_variable[]>(nqueues);
        alloc_sizes.resize(nqueues);
        max_in_queue.resize(nqueues, 0);
        states.resize(nqueues, 0);
    }
    blocking_limited_async_gpu_allocator_resource(const blocking_limited_async_gpu_allocator_resource &) = delete;
    blocking_limited_async_gpu_allocator_resource(blocking_limited_async_gpu_allocator_resource &&) = delete;
    blocking_limited_async_gpu_allocator_resource & operator=(blocking_limited_async_gpu_allocator_resource &) = delete;
    blocking_limited_async_gpu_allocator_resource && operator=(blocking_limited_async_gpu_allocator_resource &&) = delete;
    ~blocking_limited_async_gpu_allocator_resource() = default;
public:
    void * alloc(size_t qid, size_t num_bytes)
    {
        size_t qid_to_notify = std::numeric_limits<size_t>::max();

        if(states[qid]) {
            eslog::error("blag_resource: alloc error, wrong state\n");
        }
        states[qid] = true;

        if(num_bytes > mem_limit) {
            eslog::error("blag_resource: allocation size exceeeds memory limit\n");
        }

        {
            std::unique_lock<std::mutex> lock(mtx);

            size_t curr_max = max_in_queue[qid];
            size_t new_max = std::max(curr_max, num_bytes);
            size_t delta_max = new_max - curr_max;

            if(mem_alloced_sum_of_max + delta_max > mem_limit || waiting_qids.size() > 0) {
                waiting_qids.push_back(qid);
                cvs[qid].wait(lock, [&](){
                    curr_max = max_in_queue[qid];
                    new_max = std::max(curr_max, num_bytes);
                    delta_max = new_max - curr_max;
                    return (waiting_qids[0] == qid) && (mem_alloced_sum_of_max + delta_max <= mem_limit);
                });
                waiting_qids.pop_front();
                if(waiting_qids.size() > 0) {
                    qid_to_notify = waiting_qids[0];
                }
            }

            alloc_sizes[qid].push_back(num_bytes);

            if(delta_max > 0) {
                max_in_queue[qid] = new_max;
                mem_alloced_sum_of_max += delta_max;
            }
        }

        if(qid_to_notify != std::numeric_limits<size_t>::max()) {
            cvs[qid_to_notify].notify_all();
        }

        void * ptr = gpu::mgm::memalloc_device_async(queues[qid], num_bytes);
        return ptr;
    }
    void free(size_t qid, void * ptr)
    {
        if(!states[qid]) {
            eslog::error("blag_resource: free error, wrong state\n");
        }
        states[qid] = false;

        gpu::mgm::memfree_device_async(queues[qid], ptr);

        gpu::mgm::submit_host_function(queues[qid], [&,qid,ptr](){
            size_t qid_to_notify = std::numeric_limits<size_t>::max();

            {
                std::unique_lock<std::mutex> lock(mtx);

                size_t num_bytes = alloc_sizes[qid][0];
                alloc_sizes[qid].pop_front();

                size_t delta_max = 0;

                if(num_bytes == max_in_queue[qid]) {
                    size_t old_max = max_in_queue[qid];
                    size_t new_max = 0;
                    if(alloc_sizes[qid].size() > 0) {
                        new_max = *std::max_element(alloc_sizes[qid].begin(), alloc_sizes[qid].end());
                    }
                    max_in_queue[qid] = new_max;
                    delta_max = old_max - new_max;
                    mem_alloced_sum_of_max -= delta_max;
                }

                if(waiting_qids.size() > 0 && delta_max > 0) {
                    qid_to_notify = waiting_qids[0];
                }
            }

            if(qid_to_notify != std::numeric_limits<size_t>::max()) {
                cvs[qid_to_notify].notify_all();
            }
        });
    }
    size_t get_limit()
    {
        return mem_limit;
    }
};

}



#endif /* SRC_GPU_BLAG_ALLOCATOR_H_ */
