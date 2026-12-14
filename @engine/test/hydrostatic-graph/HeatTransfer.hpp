#pragma once
#include "hydrostatic/schema/Initialization.hpp"
#include "work-queue/service/WorkQueue.hpp"

namespace derivean::engine::test::hydrostaticControl {
void checkHeatTransfer(hydrostatic::Store& store, WorkQueue& queue, const hydrostatic::Initialization& initial);
} // namespace derivean::engine::test::hydrostaticControl
