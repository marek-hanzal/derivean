// Lock-free spin-then-park worker pool, persistent teams and priority-ordered task queue (489 lines).
#include "core/service/Workers.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <climits>
#include <cstdio>
#include <stdexcept>

#if defined(__APPLE__)
#include <pthread.h>
#include <pthread/qos.h>
#include <sys/sysctl.h>
#elif defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#elif defined(_M_ARM64)
#include <intrin.h>
#endif

namespace derivean::core {
namespace {

thread_local int claimCeiling = INT_MIN;

inline void cpuPause() {
#if defined(__aarch64__)
    asm volatile("isb" ::: "memory");
#elif defined(_M_ARM64)
    __isb(_ARM64_BARRIER_SY);
#elif defined(__x86_64__) || defined(_M_X64)
    _mm_pause();
#endif
}

unsigned defaultPerformanceCores() {
#if defined(__APPLE__)
    int pCores = 0;
    size_t size = sizeof(pCores);
    if (sysctlbyname("hw.perflevel0.physicalcpu", &pCores, &size, nullptr, 0) == 0 && pCores > 0)
        return unsigned(pCores);
#elif defined(_WIN32)
    DWORD bytes = 0;
    GetLogicalProcessorInformationEx(RelationProcessorCore, nullptr, &bytes);
    if (bytes > 0) {
        std::vector<char> buffer(bytes);
        auto* first = reinterpret_cast<SYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX*>(buffer.data());
        if (GetLogicalProcessorInformationEx(RelationProcessorCore, first, &bytes)) {
            BYTE highest = 0, lowest = 0xff;
            unsigned atHighest = 0;
            for (DWORD at = 0; at < bytes;) {
                const auto* core = reinterpret_cast<const SYSTEM_LOGICAL_PROCESSOR_INFORMATION_EX*>(buffer.data() + at);
                const BYTE eff = core->Processor.EfficiencyClass;
                if (eff > highest) { highest = eff; atHighest = 0; }
                if (eff == highest) ++atHighest;
                if (eff < lowest) lowest = eff;
                at += core->Size;
            }
            if (highest > lowest && atHighest > 0) return atHighest;
        }
    }
#endif
    return std::max(2u, std::thread::hardware_concurrency());
}

void applyWorkerThreadHints(WorkerQos qos, const std::string& baseName, unsigned index) {
#if defined(__APPLE__)
    if (!baseName.empty()) {
        char buf[32];
        std::snprintf(buf, sizeof(buf), "%.12s-%u", baseName.c_str(), index);
        pthread_setname_np(buf);
    }
    if (qos == WorkerQos::Interactive) {
        pthread_set_qos_class_self_np(QOS_CLASS_USER_INITIATED, 0);
    } else if (qos == WorkerQos::Background) {
        pthread_set_qos_class_self_np(QOS_CLASS_UTILITY, 0);
    }
#elif defined(_WIN32)
    (void)baseName;
    (void)index;
    if (qos == WorkerQos::Interactive) {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_NORMAL);
    } else if (qos == WorkerQos::Background) {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
    }
#else
    (void)qos;
    (void)baseName;
    (void)index;
#endif
}

} // namespace

void Workers::setCurrentThreadHints(WorkerQos qos, const char* name) {
#if defined(__APPLE__)
    if (name && name[0] != '\0') pthread_setname_np(name);
    if (qos == WorkerQos::Interactive) {
        pthread_set_qos_class_self_np(QOS_CLASS_USER_INITIATED, 0);
    } else if (qos == WorkerQos::Background) {
        pthread_set_qos_class_self_np(QOS_CLASS_UTILITY, 0);
    }
#elif defined(_WIN32)
    (void)name;
    if (qos == WorkerQos::Interactive) {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_NORMAL);
    } else if (qos == WorkerQos::Background) {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
    }
#else
    (void)qos;
    (void)name;
#endif
}

void Workers::TeamBarrier::sync(int teamSize) {
    if (teamSize <= 1) return;
    const uint64_t next = epoch.load(std::memory_order_relaxed) + 1;
    if (arrived.fetch_add(1, std::memory_order_acq_rel) + 1 == teamSize) {
        arrived.store(0, std::memory_order_relaxed);
        epoch.store(next, std::memory_order_release);
    } else {
        while (epoch.load(std::memory_order_acquire) < next) cpuPause();
    }
}

Workers::Claim::Claim(int ceiling) : previous_(claimCeiling) { claimCeiling = std::max(previous_, ceiling); }

Workers::Claim::~Claim() { claimCeiling = previous_; }

int Workers::ceiling() { return claimCeiling; }

int Workers::above(int priority, bool ordered) {
    if (priority > claimCeiling || (ordered && priority == claimCeiling)) return priority;
    throw std::logic_error("a thread waits for work that does not rank above what it holds");
}

Workers::Workers(unsigned threads, WorkerQos qos, const char* name)
    : qos_(qos), name_(name ? name : "") {
    if (threads == 0) threads = std::max(1u, defaultPerformanceCores() - 1);
    threads_.reserve(threads);
    for (unsigned index = 0; index < threads; ++index) {
        threads_.emplace_back([this, index] { loop(index); });
    }
}

Workers::~Workers() { stop(); }

void Workers::stop() {
    std::lock_guard stopLock(stopMutex_);
    bool expected = false;
    if (!stopping_.compare_exchange_strong(expected, true, std::memory_order_seq_cst)) return;
    { std::lock_guard lock(mutex_); }
    parkEpoch_.fetch_add(1, std::memory_order_seq_cst);
    parkEpoch_.notify_all();
    wake_.notify_all();
    for (auto& thread : threads_) thread.join();
}

void Workers::wakeWorkers(int needed) {
    const int sleeping = sleepingWorkers_.load(std::memory_order_seq_cst);
    if (sleeping <= 0) return;
    parkEpoch_.fetch_add(1, std::memory_order_release);
    if (needed < sleeping && needed <= 3) {
        for (int i = 0; i < needed; ++i) parkEpoch_.notify_one();
    } else {
        parkEpoch_.notify_all();
    }
}

uint64_t Workers::submit(std::function<void()> task, int priority) {
    uint64_t ticket;
    {
        std::lock_guard lock(mutex_);
        ticket = submitted_++;
        Entry entry{priority, ticket, std::move(task)};
        const auto position = std::find_if(queue_.begin(), queue_.end(), [&](const Entry& other) {
            return other.priority < entry.priority;
        });
        queue_.insert(position, std::move(entry));
        hasQueued_.store(true, std::memory_order_seq_cst);
    }
    wakeWorkers(1);
    if (helpWaiters_.load(std::memory_order_acquire) > 0) wake_.notify_all();
    return ticket;
}

bool Workers::cancelQueued(uint64_t ticket) {
    // Release the task's captures outside the pool lock.
    std::function<void()> canceled;
    {
        std::lock_guard lock(mutex_);
        const auto target = std::find_if(queue_.begin(), queue_.end(), [ticket](const Entry& entry) { return entry.order == ticket; });
        if (target == queue_.end()) return false;
        canceled = std::move(target->task);
        queue_.erase(target);
        if (queue_.empty()) hasQueued_.store(false, std::memory_order_relaxed);
    }
    return true;
}

bool Workers::runOne(std::unique_lock<std::mutex>& lock) {
    if (queue_.empty()) {
        hasQueued_.store(false, std::memory_order_relaxed);
        return false;
    }
    auto task = std::move(queue_.front().task);
    queue_.pop_front();
    if (queue_.empty()) hasQueued_.store(false, std::memory_order_relaxed);
    lock.unlock();
    // A task has nobody to hand an exception to: one that throws ends the program, on a pool thread
    // and on a thread helping in helpUntil alike, rather than surfacing in an unrelated waiter.
    [&]() noexcept { task(); }();
    lock.lock();
    if (helpWaiters_.load(std::memory_order_acquire) > 0) wake_.notify_all();
    return true;
}

void Workers::runSlotParts(ParallelSlot& slot, int slotIndex, bool applyClaim) {
    const int parts = slot.parts;
    const int count = slot.count;
    const void* body = slot.body;
    const auto invoke = slot.invoke;
    const uint32_t clearMask = ~(1u << slotIndex);
    auto finishPart = [&]() {
        if (slot.remainingParts.fetch_sub(1, std::memory_order_acq_rel) == 1) {
            std::atomic_thread_fence(std::memory_order_seq_cst);
            if (slot.callerWaiting.load(std::memory_order_relaxed))
                slot.remainingParts.notify_one();
        }
    };
    if (applyClaim) {
        const Claim claim(slot.priority);
        while (true) {
            const int part = slot.nextPart.fetch_add(1, std::memory_order_relaxed);
            if (part >= parts) return;
            if (part + 1 == parts) activeSlotsMask_.fetch_and(clearMask, std::memory_order_release);
            const int begin = int(int64_t(count) * part / parts);
            const int end = int(int64_t(count) * (part + 1) / parts);
            [&]() noexcept { invoke(body, begin, end); }();
            finishPart();
        }
    } else {
        while (true) {
            const int part = slot.nextPart.fetch_add(1, std::memory_order_relaxed);
            if (part >= parts) return;
            if (part + 1 == parts) activeSlotsMask_.fetch_and(clearMask, std::memory_order_release);
            const int begin = int(int64_t(count) * part / parts);
            const int end = int(int64_t(count) * (part + 1) / parts);
            [&]() noexcept { invoke(body, begin, end); }();
            finishPart();
        }
    }
}

bool Workers::tryWorkSlot(int ceiling) {
    uint32_t mask = activeSlotsMask_.load(std::memory_order_acquire);
    if (mask & TeamSlotBit) {
        mask &= ~TeamSlotBit;
        if ((team_.header.load(std::memory_order_relaxed) & 3ULL) == 3ULL) {
            const uint64_t h = team_.header.fetch_add(4ULL, std::memory_order_acquire);
            bool ran = false;
            if ((h & 3ULL) == 3ULL && team_.priority > ceiling) {
                uint32_t cur = team_.enroll.load(std::memory_order_relaxed);
                int tid = -1;
                while ((cur & 0x80000000u) == 0 && cur < uint32_t(team_.maxThreads)) {
                    if (team_.enroll.compare_exchange_weak(
                            cur, cur + 1u, std::memory_order_acq_rel, std::memory_order_relaxed)) {
                        tid = int(cur);
                        break;
                    }
                }
                if (tid >= 0) {
                    if (tid + 1 == team_.maxThreads)
                        activeSlotsMask_.fetch_and(~TeamSlotBit, std::memory_order_release);
                    uint32_t e = team_.enroll.load(std::memory_order_acquire);
                    while ((e & 0x80000000u) == 0) {
                        cpuPause();
                        e = team_.enroll.load(std::memory_order_acquire);
                    }
                    const int teamSize = int(e & 0x7FFFFFFFu);
                    {
                        const Claim claim(team_.priority);
                        [&]() noexcept { team_.invoke(team_.body, tid, teamSize, team_.barrier); }();
                    }
                    team_.finished.fetch_add(1, std::memory_order_release);
                    ran = true;
                }
            }
            team_.header.fetch_sub(4ULL, std::memory_order_release);
            if (ran) return true;
        }
    }
    while (mask != 0) {
        const int idx = std::countr_zero(mask);
        mask &= mask - 1;
        ParallelSlot& slot = slots_[size_t(idx)];
        if ((slot.header.load(std::memory_order_relaxed) & 3ULL) != 3ULL) continue;
        // Single hardware atomic fetch_add (zero CAS retry storm across 16 cores);
        // if the slot retired concurrently ((h & 3) != 3), release immediately without touching fields.
        const uint64_t h = slot.header.fetch_add(4ULL, std::memory_order_acquire);
        bool ran = false;
        if ((h & 3ULL) == 3ULL && slot.priority > ceiling
            && slot.nextPart.load(std::memory_order_relaxed) < slot.parts) {
            runSlotParts(slot, idx, true);
            ran = true;
        }
        slot.header.fetch_sub(4ULL, std::memory_order_release);
        if (ran) return true;
    }
    return false;
}

void Workers::loop(unsigned workerIndex) {
    applyWorkerThreadHints(qos_, name_, workerIndex);
    while (!stopping_.load(std::memory_order_acquire)) {
        if (tryWorkSlot(INT_MIN)) continue;
        if (hasQueued_.load(std::memory_order_acquire)) {
            std::unique_lock lock(mutex_);
            if (runOne(lock)) continue;
        }
        // Active spin window (~250-350 us for interactive/default, shorter for background) bridges
        // consecutive CG/multigrid barriers without kernel __ulock_wait / wake latency; idle pools park to 0% CPU.
        const int spinLimit = qos_ == WorkerQos::Background ? 1024 : 16384;
        bool found = false;
        for (int spin = 0; spin < spinLimit; ++spin) {
            if (activeSlotsMask_.load(std::memory_order_relaxed) != 0 ||
                hasQueued_.load(std::memory_order_relaxed) ||
                stopping_.load(std::memory_order_relaxed)) {
                found = true;
                break;
            }
            cpuPause();
        }
        if (found) continue;
        const uint32_t epoch = parkEpoch_.load(std::memory_order_acquire);
        sleepingWorkers_.fetch_add(1, std::memory_order_seq_cst);
        if (activeSlotsMask_.load(std::memory_order_seq_cst) != 0 ||
            hasQueued_.load(std::memory_order_seq_cst) ||
            stopping_.load(std::memory_order_seq_cst)) {
            sleepingWorkers_.fetch_sub(1, std::memory_order_relaxed);
            continue;
        }
        parkEpoch_.wait(epoch, std::memory_order_relaxed);
        sleepingWorkers_.fetch_sub(1, std::memory_order_relaxed);
    }
}

void Workers::helpUntil(const std::function<bool()>& done) {
    helpWaiters_.fetch_add(1, std::memory_order_acq_rel);
    struct Guard {
        std::atomic<int>& count;
        ~Guard() { count.fetch_sub(1, std::memory_order_release); }
    } guard{helpWaiters_};
    std::unique_lock lock(mutex_);
    while (!done()) {
        if (!stopping_.load(std::memory_order_acquire)) {
            if (!queue_.empty() && queue_.front().priority > claimCeiling && runOne(lock)) continue;
            if (activeSlotsMask_.load(std::memory_order_acquire) != 0) {
                lock.unlock();
                const bool helped = tryWorkSlot(claimCeiling);
                lock.lock();
                if (helped) continue;
            }
        }
        wake_.wait_for(lock, std::chrono::milliseconds(2));
    }
}

void Workers::notify() {
    // Taking the lock orders this after a waiter's check of its condition, so the wake is not lost.
    { std::lock_guard lock(mutex_); }
    wake_.notify_all();
}

void Workers::parallelForRaw(int count, const void* body, void (*invoke)(const void*, int, int), int grain, int priority) {
    if (count <= 0) return;
    const int maxThreads = int(threads_.size()) + 1;
    const int avail = count / std::max(1, grain);
    const int parts = avail >= 2 * maxThreads ? 2 * maxThreads : std::clamp(avail, 1, maxThreads);
    if (parts == 1) {
        invoke(body, 0, count);
        return;
    }
    static thread_local int slotCursor = 0;
    int slotIndex = -1;
    for (int probe = 0; probe < MaxParallelSlots; ++probe) {
        const int i = (slotCursor + probe) & (MaxParallelSlots - 1);
        uint64_t expected = slots_[size_t(i)].header.load(std::memory_order_relaxed);
        if ((expected & 0x3FFFFULL) == 0 &&
            slots_[size_t(i)].header.compare_exchange_strong(
                expected, expected + (1ULL << 18) + 2ULL,
                std::memory_order_acquire, std::memory_order_relaxed)) {
            slotIndex = i;
            slotCursor = (i + 1) & (MaxParallelSlots - 1);
            break;
        }
    }
    if (slotIndex < 0) {
        invoke(body, 0, count);
        return;
    }
    ParallelSlot& slot = slots_[size_t(slotIndex)];
    slot.parts = parts;
    slot.count = count;
    slot.priority = priority;
    slot.body = body;
    slot.invoke = invoke;
    slot.nextPart.store(0, std::memory_order_relaxed);
    slot.remainingParts.store(parts, std::memory_order_relaxed);
    slot.callerWaiting.store(false, std::memory_order_relaxed);
    slot.header.fetch_or(1ULL, std::memory_order_release);
    activeSlotsMask_.fetch_or(1u << slotIndex, std::memory_order_seq_cst);
    wakeWorkers(parts - 1);

    runSlotParts(slot, slotIndex, false);

    // Spin briefly over sub-ms CG/multigrid barriers (zero futex on the hot path), then park
    // cleanly via atomic::wait on long jobs (Jolt/meshing) so the caller never burns 100% CPU.
    int waitSpins = 0;
    while (slot.remainingParts.load(std::memory_order_acquire) > 0 && waitSpins < 16384) {
        ++waitSpins;
        cpuPause();
    }
    if (slot.remainingParts.load(std::memory_order_acquire) > 0) {
        slot.callerWaiting.store(true, std::memory_order_seq_cst);
        for (int rem = slot.remainingParts.load(std::memory_order_seq_cst);
             rem > 0;
             rem = slot.remainingParts.load(std::memory_order_acquire)) {
            slot.remainingParts.wait(rem, std::memory_order_acquire);
        }
        slot.callerWaiting.store(false, std::memory_order_relaxed);
    }

    // Retire slot asynchronously: clearing active+claimed lets the last departing worker
    // release the slot naturally without stalling the caller on a tail spin.
    if (activeSlotsMask_.load(std::memory_order_relaxed) & (1u << slotIndex))
        activeSlotsMask_.fetch_and(~(1u << slotIndex), std::memory_order_release);
    slot.header.fetch_and(~3ULL, std::memory_order_release);
}

void Workers::runTeamRaw(int maxThreads, const void* body,
                         void (*invoke)(const void*, int, int, TeamBarrier&), int priority) {
    const int maxP = std::clamp(maxThreads, 1, int(threads_.size()) + 1);
    if (maxP <= 1 || teamBusy_.exchange(true, std::memory_order_acquire)) {
        TeamBarrier local;
        [&]() noexcept { invoke(body, 0, 1, local); }();
        return;
    }
    while ((team_.header.load(std::memory_order_acquire) & 0x3FFFFULL) != 0) cpuPause();
    team_.header.fetch_add((1ULL << 18) + 2ULL, std::memory_order_relaxed);
    team_.maxThreads = maxP;
    team_.priority = priority;
    team_.body = body;
    team_.invoke = invoke;
    team_.enroll.store(1u, std::memory_order_relaxed);
    team_.finished.store(0, std::memory_order_relaxed);
    team_.barrier.reset();
    team_.header.fetch_or(1ULL, std::memory_order_release);
    const int sleepingBefore = sleepingWorkers_.load(std::memory_order_relaxed);
    activeSlotsMask_.fetch_or(TeamSlotBit, std::memory_order_seq_cst);
    wakeWorkers(maxP - 1);

    const int spinBudget = sleepingBefore > 0 ? 32768 : 4096;
    for (int s = 0; s < spinBudget; ++s) {
        if ((team_.enroll.load(std::memory_order_acquire) & 0x7FFFFFFFu) >= uint32_t(maxP)) break;
        cpuPause();
    }
    const uint32_t closedVal = team_.enroll.fetch_or(0x80000000u, std::memory_order_acq_rel);
    const int teamSize = int(closedVal & 0x7FFFFFFFu);
    if (activeSlotsMask_.load(std::memory_order_relaxed) & TeamSlotBit)
        activeSlotsMask_.fetch_and(~TeamSlotBit, std::memory_order_release);

    [&]() noexcept { invoke(body, 0, teamSize, team_.barrier); }();

    const int helpers = teamSize - 1;
    while (team_.finished.load(std::memory_order_acquire) < helpers) cpuPause();
    team_.header.fetch_and(~3ULL, std::memory_order_release);
    teamBusy_.store(false, std::memory_order_release);
}

} // namespace derivean::core
