#pragma once

#include "MechanicsPressureFixture.hpp"

#include "interval/schema/Interval.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "work-queue/service/WorkQueue.hpp"

namespace derivean::engine::test::interaction {
struct PressureRun {
    const char* name;
    double direction = 1;
    bool substeps = false;
    bool unilateralSearch = false;
    bool reverseProposal = false;
    bool rejectAfterFirstSubstep = false;
};

simulation::refinement::RefinementInputs prescribedPressureInputs(const PressureFixture& fixture,
                                                                  const PressureRun& run,
                                                                  const simulation::interval::Interval& root,
                                                                  const simulation::time::PhysicalInterval& sample,
                                                                  WorkQueue& readingQueue);
} // namespace derivean::engine::test::interaction
