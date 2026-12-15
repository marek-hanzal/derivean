#pragma once
#include "motion-graph/schema/MotionTrial.hpp"
#include "planet-motion/fn/RecoverMotionMaterial.hpp"
#include "planet-motion/schema/MotionLimits.hpp"
#include "refinement-graph/fn/RefinementGraph.hpp"

namespace derivean::simulation::motion {
using MotionCancellation =
    graph::Field<"motionCancellation", graph::Quantity::cancellation, graph::Scope::interval, graph::Origin::committed>;
using MotionAccuracyLimits =
    graph::Field<"motionLimits", graph::Quantity::motionLimits, graph::Scope::interval, graph::Origin::committed>;
using MotionStart =
    graph::Field<"motionStart", graph::Quantity::motionStage, graph::Scope::region, graph::Origin::committed>;
using MotionOutput = graph::Field<"motionTrial", graph::Quantity::motionTrial, graph::Scope::region>;
using MotionDecision = graph::Field<"motionDecision", graph::Quantity::decision, graph::Scope::interval>;

// One settled start, one duration. The split position encodes a request for the executive.
[[nodiscard]] std::tuple<MotionOutput, MotionDecision> proposeMotion(const graph::CalculationContext& context,
                                                                     const std::shared_ptr<const MotionStage>& source,
                                                                     std::uint64_t revision, MaterialProvider material,
                                                                     std::stop_token cancellation, MotionLimits limits);

[[nodiscard]] std::tuple<MotionOutput, MotionDecision> advanceMotionInterval(
    const refinement::SettlementOutput& settled, const refinement::IntervalInput& frame,
    const MotionAccuracyLimits& limits, const MotionCancellation& cancellation, const MotionStart& start);

using MotionGraph =
    refinement::RefinementGraphWith<graph::Source<MotionAccuracyLimits>, graph::Source<MotionCancellation>,
                                    graph::Source<MotionStart>,
                                    graph::Node<"advanceMotionInterval", "localRefinement", advanceMotionInterval>>;
} // namespace derivean::simulation::motion
