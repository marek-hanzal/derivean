#pragma once
#include "RunExpectations.hpp"
#include "calculation-execution/service/SampleStore.hpp"
#include "calculation-samples/EventContinuation.hpp"
#include <atomic>
#include <semaphore>
#include <vector>

namespace derivean::engine::test::planetChecks {
using TransferStore = execution::SampleStore<simulation::time::SampleTime, EventContinuation>;

struct TransferSnapshot {
    std::uint64_t runIdentity;
    TransferStore::View sample;
};

// A deliberately slow model operation lets the caller issue commands while that operation owns its input.
struct Hold {
    std::binary_semaphore entered{0};
    std::binary_semaphore proceed{0};

    void block() {
        entered.release();
        require(proceed.try_acquire_for(std::chrono::seconds{10}), "test did not release the blocked operation");
    }

    void wait() {
        require(entered.try_acquire_for(std::chrono::seconds{10}), "worker never reached the requested operation");
    }
};

enum class InitializationFault { none, failure, staleRun, wrongRevision, wrongTime };

struct TransferModel {
    using Snapshot = TransferSnapshot;
    using Result = std::expected<std::shared_ptr<const Snapshot>, std::string>;

    std::vector<TransferStore::View>& history;
    Hold* holdThird = nullptr;
    Hold* holdInitialization = nullptr;
    std::atomic<bool>* corruptThird = nullptr;
    std::atomic<InitializationFault>* initializationFault = nullptr;

    Result initialize(Configuration configuration, std::uint64_t runIdentity, std::stop_token cancellation, WorkQueue&);
    Result advance(const Snapshot& base, const simulation::time::PreparedSample& prepared, WorkQueue& queue,
                   std::stop_token cancellation = {});
};

using TransferRun = planetRun::RunController<TransferModel>;
} // namespace derivean::engine::test::planetChecks
