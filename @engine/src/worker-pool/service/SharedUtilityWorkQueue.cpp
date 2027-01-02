#include "worker-pool/service/SharedUtilityWorkQueue.hpp"

#include "threading/schema/ThreadQualityOfService.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "worker-pool/fn/WorkerPoolBudget.hpp"

#include <memory>
#include <mutex>

namespace derivean::engine::workerPool {
namespace {

struct SharedUtilityWorkQueueRegistry {
    std::mutex mutex;
    std::unique_ptr<core::WorkQueue> queue;
};

[[nodiscard]] SharedUtilityWorkQueueRegistry& sharedUtilityWorkQueueRegistry() {
    static SharedUtilityWorkQueueRegistry registry{};
    return registry;
}

} // namespace

SharedUtilityWorkQueueLease tryAcquireSharedUtilityWorkQueueLease() {
    auto& registry = sharedUtilityWorkQueueRegistry();
    std::unique_lock<std::mutex> lock(registry.mutex, std::try_to_lock);
    if (!lock.owns_lock()) {
        return {};
    }
    if (!registry.queue) {
        registry.queue = std::make_unique<core::WorkQueue>(computeSharedUtilityWorkQueueThreadCount(),
                                                           core::threading::ThreadQualityOfService::Utility);
    }
    return SharedUtilityWorkQueueLease{std::move(lock), registry.queue.get()};
}

} // namespace derivean::engine::workerPool
