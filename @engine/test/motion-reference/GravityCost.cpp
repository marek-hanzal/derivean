#include "Evolution.hpp"
#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include "planet-motion-step/fn/DisplaceMatter.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include <chrono>
#include <ctime>

namespace derivean::engine::test::motionReference {
namespace {
namespace motion = simulation::motion;

template <class Value> Value take(std::expected<Value, motion::MotionError> result) {
    if (!result) {
        throw std::runtime_error(result.error().reason);
    }
    return std::move(*result);
}

// Match the trial's kinematic predictor. S05 consumes only geometry and conserved mass.
world::MatterView midpoint(const world::MatterView& start) {
    motion::MotionStage stage{};
    stage.matter = start;
    stage.mesh = take(motion::connectMotion(*start->fields));
    const auto& velocities = stage.mesh.velocities;
    auto volumes = take(motion::displaceMatter(stage, velocities, intervalSeconds / 2));
    return take(motion::movedInventory(stage, start->fields->revision + 1, volumes, velocities,
                                       std::vector<motion::MotionWork>(volumes.size())));
}

simulation::gravity::GravityMechanics measure(const world::MatterView& matter, std::string_view label) {
    const auto start = std::chrono::steady_clock::now();
    const auto process = std::clock();
    auto result = take(motion::evaluateMotionGravity(matter->fields));
    const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    const double processor = static_cast<double>(std::clock() - process) / CLOCKS_PER_SEC;
    std::println("isolated-S05={} wall-s={:.9g} cpu-s={:.9g} potential-J={:.17g}", label, seconds, processor,
                 result.mechanics.potentialEnergyJoules);
    require(result.mechanics.field->fields == matter->fields, "gravity measurement lost its input");
    return std::move(result.mechanics);
}
} // namespace

void measureGravityCost(const Prediction& prediction, const MotionResult& first, const MotionResult& second) {
    for (const auto* report : {&first.report, &second.report}) {
        require(report->substeps == 1 && !report->rejectedSubsteps,
                "S05 sample count requires single uninterrupted steps");
    }
    const auto initial = measure(prediction.initial, "rest-start");
    const auto direct = initial.volumes.at(prediction.point).meanAccelerationMetersPerSecondSquared;
    compare(computeVectorLength(subtractVectors(direct, prediction.directMetersPerSecondSquared)), 0,
            "direct initial S05 acceleration m/s²", 1.e-4);
    const auto verify = [&](const MotionResult& state, std::string_view label) {
        const auto repeated = measure(state.matter, label);
        compare(repeated.potentialEnergyJoules, state.mechanics.potentialEnergyJoules, "repeated S05 energy J");
        for (std::size_t point = 0; point < repeated.volumes.size(); ++point) {
            require(repeated.volumes[point].forceNewtons == state.mechanics.volumes.at(point).forceNewtons,
                    "repeated S05 force changed on the same material");
        }
    };
    verify(first, "rest-end");
    verify(first, "moving-start");
    measure(midpoint(first.matter), "moving-predictor");
    verify(second, "moving-end");
}
} // namespace derivean::engine::test::motionReference
