#include "worker-pool/service/SharedUtilityWorkQueue.hpp"

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "concurrency/fn/WorkloadQualityOfServiceRouting.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "worker-pool/fn/WorkerPoolBudget.hpp"

#include <cstddef>
#include <memory>
#include <mutex>

namespace derivean::engine::workerPool {
namespace {

struct alignas(concurrency::cacheLineAlignmentBytes) SharedWorkQueueRegistry {
    std::mutex mutex;
    std::unique_ptr<core::WorkQueue> queue;
};

struct PerformancePoolTag {};

struct UtilityPoolTag {};

struct EfficiencyPoolTag {};

template <typename PoolTag>
[[nodiscard]] SharedWorkQueueLease tryAcquireProcessSharedWorkQueueLease(
    std::size_t threadCount, concurrency::WorkloadQualityOfServiceClass workloadClass) {
    static SharedWorkQueueRegistry registry{};
    std::unique_lock<std::mutex> lock(registry.mutex, std::try_to_lock);
    if (!lock.owns_lock()) {
        return {};
    }
    if (!registry.queue) {
        registry.queue =
            std::make_unique<core::WorkQueue>(threadCount, concurrency::resolveThreadQualityOfService(workloadClass));
    }
    return SharedWorkQueueLease{std::move(lock), registry.queue.get(),
                                static_cast<std::uint32_t>(registry.queue->threadCount())};
}

} // namespace

SharedWorkQueueLease tryAcquireSharedPerformanceWorkQueueLease() {
    return tryAcquireProcessSharedWorkQueueLease<PerformancePoolTag>(
        computeSharedPerformanceWorkQueueThreadCount(),
        concurrency::WorkloadQualityOfServiceClass::ForegroundCollisionPhysics);
}

SharedUtilityWorkQueueLease tryAcquireSharedUtilityWorkQueueLease() {
    return tryAcquireProcessSharedWorkQueueLease<UtilityPoolTag>(
        computeSharedUtilityWorkQueueThreadCount(),
        concurrency::WorkloadQualityOfServiceClass::BackgroundStreamingPreparation);
}

SharedWorkQueueLease tryAcquireSharedEfficiencyWorkQueueLease() {
    return tryAcquireProcessSharedWorkQueueLease<EfficiencyPoolTag>(
        computeSharedEfficiencyWorkQueueThreadCount(),
        concurrency::WorkloadQualityOfServiceClass::BackgroundCheckpointCompression);
}

} // namespace derivean::engine::workerPool
