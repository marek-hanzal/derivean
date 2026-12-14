#pragma once
#include "hydrostatic/schema/Initialization.hpp"
#include "hydrostatic/schema/RadialInput.hpp"
#include "work-queue/service/WorkQueue.hpp"

namespace derivean::engine::test {
void checkInitialBalance(hydrostatic::Store& store, WorkQueue& workers, const hydrostatic::Initialization& initial,
                         const simulation::hydrostatic::RadialInput& input, double forceLimit);
} // namespace derivean::engine::test
