#pragma once

#include "interval/schema/Interval.hpp"
#include "planet-initialization/schema/PhysicsStage.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::history {
class CausalHistoryLedger;
} // namespace derivean::simulation::history

namespace derivean::simulation::graph {

struct CalculationContext {
    std::uint64_t area;
    interval::Interval interval;
    time::PhysicalInterval physicalInterval;
    double requestedAccuracy;
    core::WorkQueue* workQueue = nullptr;
    history::CausalHistoryLedger* historyLedger = nullptr;
    std::uint64_t historyRunIdentifier = 0U;
    std::uint64_t historyPublishSequence = 0U;
    planetInitialization::PhysicsStage physicsStage = planetInitialization::PhysicsStage::FullImpacts;
};

} // namespace derivean::simulation::graph
