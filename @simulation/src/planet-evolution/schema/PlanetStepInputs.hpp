#pragma once

#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <stop_token>

namespace derivean::simulation::history {
class CausalHistoryLedger;
}

namespace derivean::simulation::planetEvolution {

struct PlanetStepInputs {
    core::WorkQueue* workQueue = nullptr;
    std::stop_token cancellation{};
    history::CausalHistoryLedger* historyLedger = nullptr;
    std::uint64_t historyRunIdentifier = 0U;
    std::uint64_t historyPublishSequence = 0U;
};

} // namespace derivean::simulation::planetEvolution
