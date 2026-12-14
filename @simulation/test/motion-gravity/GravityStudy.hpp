#pragma once
#include "gravity-spheres/SphereGeometry.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "motion-gravity/GravityComparison.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace derivean::simulation::test::motionGravityStudy {
using Fields = std::shared_ptr<const world::MaterialFields>;

inline Fields sphere(unsigned refinement) {
    constexpr double density = 4000;
    const auto radiusMeters = std::cbrt(3e22 / (4 * density * std::numbers::pi));
    std::vector<world::MaterialPointInput> points;
    for (const auto& extent : gravitySpheres::sphereVolumes(radiusMeters, refinement, gravitySpheres::Shape::solid)) {
        points.push_back({extent, {{1, density * materialVolumeCubicMeters(extent)}}, 0, {}});
    }
    return world::assembleMaterialFields(points, 1).value();
}

inline Fields displaced(const Fields& source, double fraction) {
    auto candidate = std::make_shared<world::MaterialFields>(*source);
    for (auto& extent : candidate->extents) {
        for (auto& position : extent.cornersMeters) {
            const auto displacement = addVectors(position, world::Vector3Double{position.coordinateY, 0, 0});
            position = addVectors(position, scaleVector(displacement, fraction));
        }
    }
    return candidate;
}

inline GravityComparison comparisonErrors(const gravity::GravityMechanics& current,
                                          const gravity::GravityMechanics& reference) {
    if (reference.volumes.empty()) {
        throw std::invalid_argument("Gravity comparison requires a nonempty reference");
    }
    GravityComparison result;
    result.relativeEnergy = current.potentialEnergyJoules / reference.potentialEnergyJoules - 1;
    const auto length = [](world::Vector3Double vector) {
        return std::hypot(vector.coordinateX, vector.coordinateY, vector.coordinateZ);
    };
    for (std::size_t point = 0; point < reference.volumes.size(); ++point) {
        const auto& measured = current.volumes.at(point);
        const auto& expected = reference.volumes[point];
        const double magnitude = length(expected.forceNewtons);
        double radius = 0;
        for (auto corner : reference.field->fields->extents[point].cornersMeters) {
            radius = std::max(radius, length(subtractVectors(corner, expected.centroidMeters)));
        }
        const double difference = length(subtractVectors(measured.forceNewtons, expected.forceNewtons));
        const double torqueDifference =
            length(subtractVectors(measured.torqueAboutCentroidNewtonMeters, expected.torqueAboutCentroidNewtonMeters));
        const double torqueScale = radius * magnitude;
        // An isolated volume has no mutual force. Keep its absolute errors out of the dimensionless maxima.
        if (magnitude > 0 && torqueScale > 0 && std::isfinite(torqueScale)) {
            result.maximumRelativeForce = std::max(result.maximumRelativeForce, difference / magnitude);
            result.maximumScaledTorque = std::max(result.maximumScaledTorque, torqueDifference / torqueScale);
        } else {
            ++result.unscaledVolumes;
            result.maximumUnscaledForceNewtons = std::max(result.maximumUnscaledForceNewtons, difference);
            result.maximumUnscaledTorqueNewtonMeters =
                std::max(result.maximumUnscaledTorqueNewtonMeters, torqueDifference);
        }
        result.maximumAccelerationMetersPerSecondSquared = std::max(
            result.maximumAccelerationMetersPerSecondSquared, difference / reference.field->massesKilograms[point]);
        result.maximumRelativeSelfEnergy = std::max(
            result.maximumRelativeSelfEnergy, std::abs(measured.selfEnergyJoules / expected.selfEnergyJoules - 1));
    }
    return result;
}

inline void compare(const gravity::GravityMechanics& current, const gravity::GravityMechanics& reference) {
    const auto errors = comparisonErrors(current, reference);
    std::printf("energy %.9g relative", errors.relativeEnergy);
    if (errors.unscaledVolumes < reference.volumes.size()) {
        std::printf(", force %.9g relative, acceleration %.9g m/s^2, torque %.9g scaled", errors.maximumRelativeForce,
                    errors.maximumAccelerationMetersPerSecondSquared, errors.maximumScaledTorque);
    } else {
        std::printf(", acceleration %.9g m/s^2", errors.maximumAccelerationMetersPerSecondSquared);
    }
    if (errors.unscaledVolumes) {
        std::printf(", absolute force %.9g N, absolute torque %.9g N m (unscaled count %zu)",
                    errors.maximumUnscaledForceNewtons, errors.maximumUnscaledTorqueNewtonMeters,
                    errors.unscaledVolumes);
    }
    std::printf(", self %.9g relative\n", errors.maximumRelativeSelfEnergy);
}

inline double work(const motion::MotionGravity& first, const motion::MotionGravity& second) {
    world::CompensatedSum total{};
    for (std::size_t point = 0; point < first.cornerForcesNewtons.size(); ++point) {
        const auto& start = first.mechanics.field->fields->extents[point];
        const auto& end = second.mechanics.field->fields->extents[point];
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto force =
                addVectors(first.cornerForcesNewtons[point][corner], second.cornerForcesNewtons[point][corner]);
            const auto displacement = subtractVectors(end.cornersMeters[corner], start.cornersMeters[corner]);
            accumulate(total, 0.5 * computeDotProduct(force, displacement));
        }
    }
    return combined(total);
}

// Planet studies consume the immutable fields from the caller's published S08 sample.
inline motion::MotionGravity evaluate(const Fields& sources, const motion::GravityBatch& runBatch = {}) {
    using Timer = std::chrono::steady_clock;
    const auto start = Timer::now();
    auto candidate = motion::evaluateMotionGravity(sources, {}, runBatch);
    if (!candidate) {
        throw std::runtime_error(candidate.error().reason);
    }
    const auto elapsed = std::chrono::duration<double>(Timer::now() - start).count();
    std::printf("%zu sources, motion %.9g s, %.17g J\n", sources->extents.size(), elapsed,
                candidate->mechanics.potentialEnergyJoules);
    return std::move(*candidate);
}

inline void measure(const Fields& fields, bool includeWork) {
    using Timer = std::chrono::steady_clock;
    const auto verify = [](const motion::MotionGravity& measured) {
        const auto start = Timer::now();
        auto reference =
            gravity::gravityMechanics(gravity::assembleGravityField(measured.mechanics.field->fields).value());
        if (!reference) {
            throw std::runtime_error(reference.error());
        }
        const auto elapsed = std::chrono::duration<double>(Timer::now() - start).count();
        std::printf("S05 %.9g s, %.17g J\n", elapsed, reference->potentialEnergyJoules);
        compare(measured.mechanics, *reference);
        return reference->potentialEnergyJoules;
    };
    const auto initial = evaluate(fields);
    const double originalEnergy = verify(initial);
    if (!includeWork) {
        return;
    }
    const auto middle = evaluate(displaced(fields, 0.0005));
    const auto final = evaluate(displaced(fields, 0.001));
    const double released = initial.mechanics.potentialEnergyJoules - final.mechanics.potentialEnergyJoules;
    const double reference = originalEnergy - verify(final);
    std::printf("work %.17g J, relative differences S05 %.9g, one panel %.9g, two panels %.9g\n", released,
                reference / released - 1, work(initial, final) / released - 1,
                (work(initial, middle) + work(middle, final)) / released - 1);
}
} // namespace derivean::simulation::test::motionGravityStudy
