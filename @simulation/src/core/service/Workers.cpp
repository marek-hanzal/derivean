#include "core/service/WorkersInternal.hpp"

#include <algorithm>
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

namespace derivean::core {
namespace {

thread_local int claimCeiling = INT_MIN;

} // namespace

namespace detail {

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
    if (qos == WorkerQos::Interactive) SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_NORMAL);
    else if (qos == WorkerQos::Background) SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
#else
    (void)qos; (void)baseName; (void)index;
#endif
}

} // namespace detail

void Workers::setCurrentThreadHints(WorkerQos qos, const char* name) {
#if defined(__APPLE__)
    if (name && name[0] != '\0') pthread_setname_np(name);
    if (qos == WorkerQos::Interactive) pthread_set_qos_class_self_np(QOS_CLASS_USER_INITIATED, 0);
    else if (qos == WorkerQos::Background) pthread_set_qos_class_self_np(QOS_CLASS_UTILITY, 0);
#elif defined(_WIN32)
    (void)name;
    if (qos == WorkerQos::Interactive) SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_NORMAL);
    else if (qos == WorkerQos::Background) SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
#else
    (void)qos; (void)name;
#endif
}

void Workers::TeamBarrier::sync(int teamSize) {
    if (teamSize <= 1) return;
    // Pack generation in bits [63:1] and a parked-waiter flag in bit 0: uncontended barriers
    // skip notify_all(), while contended threads park via atomic::wait instead of convoy-spinning.
    const uint64_t nextGen = (epoch.load(std::memory_order_relaxed) >> 1) + 1;
    const uint64_t nextEpoch = nextGen << 1;
    if (arrived.fetch_add(1, std::memory_order_acq_rel) + 1 == teamSize) {
        arrived.store(0, std::memory_order_relaxed);
        if (epoch.exchange(nextEpoch, std::memory_order_acq_rel) & 1ULL) epoch.notify_all();
        return;
    }
    for (int spins = 0; spins < 2048; ++spins) {
        if ((epoch.load(std::memory_order_acquire) >> 1) >= nextGen) return;
        detail::cpuPause();
    }
    for (int yields = 0; yields < 2; ++yields) {
        std::this_thread::yield();
        if ((epoch.load(std::memory_order_acquire) >> 1) >= nextGen) return;
    }
    while (true) {
        uint64_t obs = epoch.load(std::memory_order_acquire);
        if ((obs >> 1) >= nextGen) return;
        if ((obs & 1ULL) == 0) {
            if (epoch.compare_exchange_strong(obs, obs | 1ULL, std::memory_order_acq_rel, std::memory_order_acquire))
                obs |= 1ULL;
            else if ((obs >> 1) >= nextGen) return;
        }
        epoch.wait(obs, std::memory_order_acquire);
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
    if (threads == 0) threads = std::max(1u, detail::defaultPerformanceCores() - 1);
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
    [&]() noexcept { task(); }();
    lock.lock();
    if (helpWaiters_.load(std::memory_order_acquire) > 0) wake_.notify_all();
    return true;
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
    { std::lock_guard lock(mutex_); }
    wake_.notify_all();
}

} // namespace derivean::core
