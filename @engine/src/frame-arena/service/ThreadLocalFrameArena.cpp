#include "frame-arena/service/ThreadLocalFrameArena.hpp"

#include "frame-arena/constant/FrameArenaConstants.hpp"

#include <algorithm>
#include <memory>
#include <mutex>
#include <vector>

namespace derivean::engine::frameArena {
namespace {

thread_local LinearBumpArena* initializedCurrentThreadFrameArena = nullptr;

struct alignas(frameArenaCacheLineAlignmentBytes) ThreadArenaRegistry {
    std::mutex registryMutex;
    std::vector<const LinearBumpArena*> arenas;

    void registerArena(const LinearBumpArena* arena) {
        const std::scoped_lock lock(registryMutex);
        arenas.push_back(arena);
    }

    void unregisterArena(const LinearBumpArena* arena) noexcept {
        try {
            const std::scoped_lock lock(registryMutex);
            std::erase(arenas, arena);
        } catch (...) {
            return;
        }
    }

    [[nodiscard]] AggregatedFrameArenaStatistics collectStatistics() {
        AggregatedFrameArenaStatistics aggregated{};
        const std::scoped_lock lock(registryMutex);
        aggregated.registeredThreadArenaCount = arenas.size();
        for (const LinearBumpArena* arena : arenas) {
            if (arena == nullptr) {
                continue;
            }
            const FrameArenaStatistics snapshot = arena->statistics();
            aggregated.totalCapacityBytes += snapshot.capacityBytes;
            aggregated.totalUsedBytes += snapshot.usedBytes;
            aggregated.totalPeakUsedBytes += snapshot.peakUsedBytes;
            aggregated.totalAllocationCount += snapshot.allocationCount;
            aggregated.totalResetCount += snapshot.resetCount;
            aggregated.totalOverflowFallbackCount += snapshot.overflowFallbackCount;
            aggregated.totalOverflowFallbackBytes += snapshot.overflowFallbackBytes;
        }
        return aggregated;
    }
};

[[nodiscard]] std::shared_ptr<ThreadArenaRegistry> sharedFrameArenaRegistry() {
    static const auto registry = std::make_shared<ThreadArenaRegistry>();
    return registry;
}

[[nodiscard]] std::shared_ptr<ThreadArenaRegistry> sharedScratchArenaRegistry() {
    static const auto registry = std::make_shared<ThreadArenaRegistry>();
    return registry;
}

class RegisteredThreadLocalArena final {
  public:
    RegisteredThreadLocalArena(std::shared_ptr<ThreadArenaRegistry> registry, std::size_t capacityBytes,
                               LinearBumpArena** fastPointerSlot)
        : registry_(std::move(registry)), arena_(capacityBytes), memoryResource_(arena_),
          fastPointerSlot_(fastPointerSlot) {
        if (registry_ != nullptr) {
            registry_->registerArena(&arena_);
        }
        if (fastPointerSlot_ != nullptr) {
            *fastPointerSlot_ = &arena_;
        }
    }

    ~RegisteredThreadLocalArena() noexcept {
        if (fastPointerSlot_ != nullptr) {
            *fastPointerSlot_ = nullptr;
        }
        if (registry_ != nullptr) {
            registry_->unregisterArena(&arena_);
        }
    }

    RegisteredThreadLocalArena(const RegisteredThreadLocalArena&) = delete;
    RegisteredThreadLocalArena& operator=(const RegisteredThreadLocalArena&) = delete;
    RegisteredThreadLocalArena(RegisteredThreadLocalArena&&) = delete;
    RegisteredThreadLocalArena& operator=(RegisteredThreadLocalArena&&) = delete;

    [[nodiscard]] LinearBumpArena& arena() noexcept {
        return arena_;
    }

    [[nodiscard]] FrameArenaMemoryResource& memoryResource() noexcept {
        return memoryResource_;
    }

  private:
    std::shared_ptr<ThreadArenaRegistry> registry_;
    LinearBumpArena arena_;
    FrameArenaMemoryResource memoryResource_;
    LinearBumpArena** fastPointerSlot_ = nullptr;
};

[[nodiscard]] RegisteredThreadLocalArena& currentThreadFrameSlot() {
    thread_local RegisteredThreadLocalArena slot{sharedFrameArenaRegistry(), defaultMainThreadFrameArenaCapacityBytes,
                                                 &initializedCurrentThreadFrameArena};
    return slot;
}

[[nodiscard]] RegisteredThreadLocalArena& currentThreadScratchSlot() {
    thread_local RegisteredThreadLocalArena slot{sharedScratchArenaRegistry(),
                                                 defaultWorkerThreadScratchArenaCapacityBytes, nullptr};
    return slot;
}

} // namespace

LinearBumpArena& acquireCurrentThreadFrameArena() {
    return currentThreadFrameSlot().arena();
}

FrameArenaMemoryResource& acquireCurrentThreadFrameMemoryResource() {
    return currentThreadFrameSlot().memoryResource();
}

LinearBumpArena& acquireCurrentThreadScratchArena() {
    return currentThreadScratchSlot().arena();
}

FrameArenaMemoryResource& acquireCurrentThreadScratchMemoryResource() {
    return currentThreadScratchSlot().memoryResource();
}

void resetCurrentThreadFrameArena() noexcept {
    if (initializedCurrentThreadFrameArena != nullptr) {
        initializedCurrentThreadFrameArena->reset();
    }
}

AggregatedFrameArenaStatistics collectAggregatedFrameArenaStatistics() {
    return sharedFrameArenaRegistry()->collectStatistics();
}

AggregatedFrameArenaStatistics collectAggregatedScratchArenaStatistics() {
    return sharedScratchArenaRegistry()->collectStatistics();
}

} // namespace derivean::engine::frameArena
