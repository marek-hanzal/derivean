#include "planet-run/fn/PlanetDerivation.hpp"
#include "motion-accuracy/fn/MotionAccuracy.hpp"
#include "planet-run/constant/InitialPointCount.hpp"
#include "planet-run/fn/PlanetGraph.hpp"

namespace derivean::engine::planetRun {
refinement::RefinementLimits planetRefinementLimits(std::size_t initialPointCount) {
    refinement::RefinementLimits limits;
    // At most the storage of a single full four-child partition, allocated by local need.
    const auto points = initialPointCount <= initialPointCounts.back() ? 4 * initialPointCount : 0;
    limits.matter.maximumResultPoints = points;
    const auto steps = simulation::motion::MotionLimits{}.maximumSubsteps;
    limits.maximumEvaluations = PlanetGraph::plan.nodes.size() * (2 * steps - 1 + limits.maximumSpatialRepairs);
    const auto references = limits.budget.stateBytes / sizeof(world::SpatialEntry);
    limits.budget.work = points * points + (limits.maximumSpatialRepairs + 1) * (references + 2 * points) + steps;
    return limits;
}

PlanetDerivation planetDerivation(const Snapshot& base, std::stop_token cancellation) {
    return {base.sample->matter, std::make_shared<const std::vector<std::size_t>>(base.layerByPoint), base.mechanics,
            cancellation};
}

simulation::refinement::RefinementInputs planetRefinementInputs(const PlanetDerivation& derivation,
                                                                std::size_t pointLimit) {
    return {.requests = simulation::motion::motionAccuracy(pointLimit, derivation.cancellation)};
}
} // namespace derivean::engine::planetRun
