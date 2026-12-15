#include "PressureResolution.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include "planet-motion-stage/fn/StepResolution.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include <print>

namespace derivean::engine::test::motionReference {
namespace {
namespace motion = simulation::motion;
constexpr double bulkPascals = 6.e6;
constexpr double frequencyPerSecond = 4;
constexpr double pressurePascals = 1.e6;

// Prescribe a linear response on the unit simplex for the estimator alone. The X edge
// has length one metre, so an extension of u metres increases the volume by fraction u.
motion::MotionStage pressureProbe(bool includeRemote) {
    std::vector<world::MaterialPointInput> points;
    std::vector<world::MaterialVolume> volumes;
    for (double offset : {0., 4.}) {
        volumes.push_back({{{{offset, 0, 0}, {offset + 1, 0, 0}, {offset, 1, 0}, {offset, 0, 1}}}});
        constexpr double densityKilogramsPerCubicMeter = 6.e6;
        points.push_back({volumes.back(), {{0, densityKilogramsPerCubicMeter / 6}}, 1.e6, {}});
        if (!includeRemote) {
            break;
        }
    }
    const auto layout = motion::motionLayout(volumes);
    require(layout.has_value(), "cannot lay out independent pressure probes");
    const auto matter = world::makeMatterView(points, 1, *layout);
    require(matter.has_value(), "cannot store independent pressure probes");
    const auto material = [](const world::MaterialFields& fields,
                             std::stop_token) -> std::expected<motion::MotionMaterial, motion::MotionError> {
        motion::MotionMaterial result;
        result.states.resize(fields.extents.size());
        for (auto& state : result.states) {
            state.pressurePascals = pressurePascals;
        }
        result.soundSpeedMetersPerSecond.resize(fields.extents.size(), 1);
        return result;
    };
    auto stage = motion::evaluateStage(*matter, material, {});
    require(stage && (!includeRemote || stage->mesh.components[0] != stage->mesh.components[1]),
            "pressure probes must be separate");
    return std::move(*stage);
}

// Propagate the isolated linear oscillator twice with the actual half-step predictor
// and mean endpoint velocity. This calculation does not use the three-acceleration estimate.
double positionAfter(double position, double speed, double seconds, unsigned pieces) {
    const double duration = seconds / pieces;
    for (unsigned piece = 0; piece < pieces; ++piece) {
        const double midpoint = position + speed * duration / 2;
        const double updated = speed - frequencyPerSecond * frequencyPerSecond * midpoint * duration;
        position += (speed + updated) * duration / 2;
        speed = updated;
    }
    return position;
}

void checkOscillator(const motion::MotionStage& original, double position, double speed, double seconds, double boost,
                     bool expectRejection) {
    auto start = original;
    auto middle = original;
    auto end = original;
    const auto prescribe = [&](motion::MotionStage& stage, double coordinate, double load) {
        stage.mesh.velocities[0].fill({boost, 0, 0});
        stage.mesh.velocities[0][1].coordinateX += speed;
        auto& acceleration = stage.forces.accelerationMetersPerSecondSquared[0];
        acceleration.fill({load, 0, 0});
        acceleration[1].coordinateX -= frequencyPerSecond * frequencyPerSecond * coordinate;
        stage.material.states[0].pressurePascals = pressurePascals - bulkPascals * (coordinate - position);
    };
    const double full = positionAfter(position, speed, seconds, 1);
    const double halves = positionAfter(position, speed, seconds, 2);
    prescribe(start, position, 0);
    prescribe(middle, position + speed * seconds / 2, boost);
    prescribe(end, full, -boost);
    const bool independent = end.material.states.size() == 2;
    if (independent) {
        end.material.states[1].pressurePascals += 1.e6;
    }
    const double difference = bulkPascals * std::abs(halves - full);
    const double allowance = 0.01 * bulkPascals * std::abs(full - position) + 0.1;
    const auto estimate = [&] {
        return motion::unresolvedPressureChange(start, middle, end, seconds, 0.001);
    };
    const auto offender = estimate();
    require((difference > allowance) == expectRejection && (expectRejection ? offender == 0 : !offender),
            std::format("pressure oscillator x={} m speed={} m/s boost={} m/s duration={} s difference={} Pa "
                        "limit={} Pa expected rejection={} offending owner={}",
                        position, speed, boost, seconds, difference, allowance, expectRejection, offender.value_or(2)));
    if (expectRejection && independent) {
        middle.forces.reactionPoints = {1};
        require(estimate() == 0, "an isolated contact suppressed another pressure check");
        middle.forces.reactionPoints = {0};
        require(!estimate(), "a unilateral reaction entered the smooth pressure estimate");
        middle.forces.reactionPoints.clear();
        end.mesh.neighbors[0][0] = 1;
        end.mesh.neighbors[1][0] = 0;
        require(!estimate(), "a changed pressure support entered the smooth estimate");
    }
}
} // namespace

void checkPressureResolution() {
    for (const bool includeRemote : {false, true}) {
        const auto initial = pressureProbe(includeRemote);
        for (double boost : {0., 128.}) {
            checkOscillator(initial, 0, 0, 0.11, boost, false);
            checkOscillator(initial, 1.e-5, 0, 0.11, boost, false);
            for (double speed : {-1.e-8, 0., 1.e-8}) {
                checkOscillator(initial, 0.01, speed, 0.09, boost, false);
                checkOscillator(initial, 0.01, speed, 0.11, boost, true);
            }
            checkOscillator(initial, 0.01, 0.004, 0.05, boost, true);
        }
    }
    // The true difference can sit between the coarse and refined scales even
    // with an exact linear acceleration response. Keep both acceptance tests distinct.
    const double full = positionAfter(0.01, 0, 0.0998, 1);
    const double halves = positionAfter(0.01, 0, 0.0998, 2);
    const double difference = bulkPascals * std::abs(halves - full);
    const double coarseLimit = 0.01 * bulkPascals * std::abs(full - 0.01) + 0.1;
    const double refinedLimit = 0.01 * bulkPascals * std::abs(halves - 0.01) + 0.1;
    std::println("linear pressure difference={} Pa coarse-limit={} Pa refined-limit={} Pa", difference, coarseLimit,
                 refinedLimit);
    require(difference <= coarseLimit && difference > refinedLimit, "pressure scale example lost its separation");
    std::println(
        "pressure increment checks=36, isolated and paired volumes, translation, compression reversal and contact");
}
} // namespace derivean::engine::test::motionReference
