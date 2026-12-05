#include "core/service/WorkersInternal.hpp"

#include <algorithm>
#include <bit>
#include <climits>

namespace derivean::core {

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
    auto drain = [&]() {
        while (true) {
            const int part = slot.nextPart.fetch_add(1, std::memory_order_relaxed);
            if (part >= parts) return;
            if (part + 1 == parts) activeSlotsMask_.fetch_and(clearMask, std::memory_order_release);
            const int begin = int(int64_t(count) * part / parts);
            const int end = int(int64_t(count) * (part + 1) / parts);
            [&]() noexcept { invoke(body, begin, end); }();
            finishPart();
        }
    };
    if (applyClaim) {
        const Claim claim(slot.priority);
        drain();
    } else {
        drain();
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
                    for (int spins = 0; (e & 0x80000000u) == 0; e = team_.enroll.load(std::memory_order_acquire)) {
                        if (++spins >= 4096) { spins = 0; std::this_thread::yield(); }
                        else detail::cpuPause();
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
    detail::applyWorkerThreadHints(qos_, name_, workerIndex);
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
            detail::cpuPause();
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

    int waitSpins = 0;
    while (slot.remainingParts.load(std::memory_order_acquire) > 0 && waitSpins < 16384) {
        ++waitSpins;
        detail::cpuPause();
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
    for (int spins = 0; (team_.header.load(std::memory_order_acquire) & 0x3FFFFULL) != 0; ) {
        if (++spins >= 4096) { spins = 0; std::this_thread::yield(); }
        else detail::cpuPause();
    }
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
        detail::cpuPause();
    }
    const uint32_t closedVal = team_.enroll.fetch_or(0x80000000u, std::memory_order_acq_rel);
    const int teamSize = int(closedVal & 0x7FFFFFFFu);
    if (activeSlotsMask_.load(std::memory_order_relaxed) & TeamSlotBit)
        activeSlotsMask_.fetch_and(~TeamSlotBit, std::memory_order_release);

    [&]() noexcept { invoke(body, 0, teamSize, team_.barrier); }();

    const int helpers = teamSize - 1;
    for (int spins = 0; team_.finished.load(std::memory_order_acquire) < helpers; ) {
        if (++spins >= 4096) { spins = 0; std::this_thread::yield(); }
        else detail::cpuPause();
    }
    team_.header.fetch_and(~3ULL, std::memory_order_release);
    teamBusy_.store(false, std::memory_order_release);
}

} // namespace derivean::core
