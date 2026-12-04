#pragma once

#include "core/service/Workers.hpp"

#include <Jolt/Core/FixedSizeFreeList.h>
#include <Jolt/Core/JobSystem.h>

#include <atomic>
#include <condition_variable>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

namespace derivean {

// Bridges Jolt Physics jobs directly onto the engine's Interactive P-core `planet::Workers` pool
// without inheriting from Jolt's RTTI-free `JobSystemWithBarrier` (eliminating dedicated Jolt
// worker threads while scaling physics across all performance cores).
class WorkersJobSystem final : public JPH::JobSystem {
public:
    WorkersJobSystem(JPH::uint maxJobs, JPH::uint maxBarriers)
        : maxBarriers_(maxBarriers), barriers_(std::make_unique<BarrierImpl[]>(maxBarriers)) {
        jobs_.Init(maxJobs, maxJobs);
    }

    void bind(core::Workers* workers) noexcept {
        workers_.store(workers, std::memory_order_release);
    }

    int GetMaxConcurrency() const override {
        const core::Workers* pool = workers_.load(std::memory_order_acquire);
        return pool ? int(pool->threads()) + 1 : 1;
    }

    JobHandle CreateJob(const char* name, JPH::ColorArg color, const JobFunction& fn,
                        JPH::uint32 numDependencies = 0) override {
        Job* job = allocateJob(name, color, fn, numDependencies);
        JobHandle handle(job);
        if (numDependencies == 0) QueueJob(job);
        return handle;
    }

    void CreateJobs(const char* name, JPH::ColorArg color, const JobFunction& fn,
                    JobHandle* outJobs, JPH::uint32 numJobs, JPH::uint32 numDependencies = 0) override {
        for (JPH::uint32 i = 0; i < numJobs; ++i) {
            Job* job = allocateJob(name, color, fn, numDependencies);
            outJobs[i] = JobHandle(job);
        }
        if (numDependencies == 0 && numJobs > 0) {
            std::vector<Job*> raw(numJobs);
            for (JPH::uint32 i = 0; i < numJobs; ++i) raw[i] = outJobs[i].GetPtr();
            QueueJobs(raw.data(), numJobs);
        }
    }

    Barrier* CreateBarrier() override {
        for (JPH::uint i = 0; i < maxBarriers_; ++i) {
            bool expected = false;
            if (barriers_[i].inUse.compare_exchange_strong(expected, true, std::memory_order_acq_rel)) {
                return &barriers_[i];
            }
        }
        return nullptr;
    }

    void DestroyBarrier(Barrier* barrier) override {
        if (!barrier) return;
        auto* b = static_cast<BarrierImpl*>(barrier);
        b->inUse.store(false, std::memory_order_release);
    }

    void WaitForJobs(Barrier* barrier) override {
        if (!barrier) return;
        static_cast<BarrierImpl*>(barrier)->wait();
    }

protected:
    // Fast-path single jobs inline to eliminate mutex/condvar wakeup jitter on light frames;
    // multi-job batches fan out across all P-cores with RAII JobHandles (zero leak on pool stop).
    void QueueJob(Job* job) override {
        JobHandle handle(job);
        handle.GetPtr()->Execute();
    }

    void QueueJobs(Job** jobs, JPH::uint numJobs) override {
        if (numJobs == 0) return;
        core::Workers* pool = workers_.load(std::memory_order_acquire);
        if (numJobs == 1 || !pool) {
            for (JPH::uint i = 0; i < numJobs; ++i) {
                JobHandle handle(jobs[i]);
                handle.GetPtr()->Execute();
            }
            return;
        }
        for (JPH::uint i = 1; i < numJobs; ++i) {
            JobHandle handle(jobs[i]);
            pool->submit([handle = std::move(handle)] {
                const core::Workers::Claim claim(core::Workers::Leaf);
                handle.GetPtr()->Execute();
            }, core::Workers::Leaf);
        }
        JobHandle first(jobs[0]);
        first.GetPtr()->Execute();
    }

    void FreeJob(Job* job) override {
        jobs_.DestructObject(job);
    }

private:
    class BarrierImpl final : public Barrier {
    public:
        std::atomic<bool> inUse{false};

        void AddJob(const JobHandle& handle) override {
            Job* job = handle.GetPtr();
            if (!job) return;
            job->AddRef();
            {
                std::lock_guard lock(mu_);
                ++pending_;
                list_.push_back(job);
            }
            if (!job->SetBarrier(this)) {
                std::lock_guard lock(mu_);
                --pending_;
                if (pending_ == 0) cv_.notify_all();
            } else {
                cv_.notify_one();
            }
        }

        void AddJobs(const JobHandle* handles, JPH::uint numHandles) override {
            for (JPH::uint i = 0; i < numHandles; ++i) AddJob(handles[i]);
        }

        void wait() {
            std::unique_lock lock(mu_);
            size_t scan = 0;
            while (pending_ > 0) {
                Job* runnable = nullptr;
                while (scan < list_.size()) {
                    Job* cand = list_[scan++];
                    if (cand->CanBeExecuted()) {
                        runnable = cand;
                        break;
                    }
                }
                if (runnable) {
                    lock.unlock();
                    runnable->Execute();
                    lock.lock();
                    continue;
                }
                // Re-scan if new jobs arrived or dependencies cleared; otherwise wait briefly for workers.
                bool foundReady = false;
                for (Job* cand : list_) {
                    if (cand->CanBeExecuted()) { foundReady = true; break; }
                }
                if (foundReady) {
                    scan = 0;
                    continue;
                }
                cv_.wait(lock);
                scan = 0;
            }
            std::vector<Job*> toRelease;
            toRelease.swap(list_);
            lock.unlock();
            for (Job* job : toRelease) job->Release();
        }

    protected:
        void OnJobFinished(Job*) override {
            std::lock_guard lock(mu_);
            --pending_;
            cv_.notify_all();
        }

    private:
        std::mutex mu_;
        std::condition_variable cv_;
        size_t pending_{0};
        std::vector<Job*> list_;
    };

    Job* allocateJob(const char* name, JPH::ColorArg color, const JobFunction& fn, JPH::uint32 numDependencies) {
        JPH::uint32 index = JPH::FixedSizeFreeList<Job>::cInvalidObjectIndex;
        for (;;) {
            index = jobs_.ConstructObject(name, color, this, fn, numDependencies);
            if (index != JPH::FixedSizeFreeList<Job>::cInvalidObjectIndex) break;
            std::this_thread::yield();
        }
        return &jobs_.Get(index);
    }

    JPH::FixedSizeFreeList<Job> jobs_;
    JPH::uint maxBarriers_{0};
    std::unique_ptr<BarrierImpl[]> barriers_;
    std::atomic<core::Workers*> workers_{nullptr};
};

} // namespace derivean
