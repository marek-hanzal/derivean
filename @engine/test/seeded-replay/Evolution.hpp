#pragma once
#include "calculation-execution/service/SampleStore.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <variant>

namespace derivean::engine::test::seededReplay {
// Only S03 samples cross this boundary. In particular there is no initialization continuation.
using EvolutionStore = execution::SampleStore<simulation::time::SampleTime, std::monostate>;

void compareEvolution(EvolutionStore& first, EvolutionStore& second, WorkQueue& workers);
} // namespace derivean::engine::test::seededReplay
