#pragma once

#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <stop_token>

namespace derivean::simulation::history {
class CausalHistoryLedger;
}

namespace derivean::simulation::planetColumns {
struct PlanetColumnBalance;
}

namespace derivean::simulation::planetEvolution {

struct PlanetStepInputs {
    core::WorkQueue* workQueue = nullptr;
    std::stop_token cancellation{};
    history::CausalHistoryLedger* historyLedger = nullptr;
    std::uint64_t historyRunIdentifier = 0U;
    std::uint64_t historyPublishSequence = 0U;
    // Optional pre-validated balance of committedColumns (e.g. cached on PlanetModel) to avoid redundant re-scanning.
    const planetColumns::PlanetColumnBalance* precomputedCommittedBalance = nullptr;
};

} // namespace derivean::simulation::planetEvolution
