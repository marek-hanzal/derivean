#pragma once
#include "gravity-spheres/SphereGeometry.hpp"
#include "gravity/fn/Gravity.hpp"
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "hydrostatic/fn/Radial.hpp"
#include "initial-planet/fn/InitialPlanet.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include <chrono>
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

template <class Redistribute> Fields planet(unsigned refinement, const Redistribute& redistribute) {
    const auto solution = hydrostatic::solveRadial(initialPlanet::prepare({}, 4).value()).value();
    std::vector<hydrostatic::GeometryLayer> layers;
    for (const auto& shell : solution.shells) {
        layers.push_back({shell.components, shell.volumeCubicMeters, shell.internalEnergyJoules});
    }
    auto geometry = hydrostatic::buildHydrostaticGeometry(layers, refinement, 0).value();
    auto source = world::assembleMaterialFields(geometry.points, 1).value();
    redistribute(geometry.points, *source, hydrostatic::recoverMaterialStates(*source).value());
    return world::assembleMaterialFields(geometry.points, 1).value();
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

inline void compare(const gravity::GravityMechanics& current, const gravity::GravityMechanics& reference) {
    double maximumForce = 0;
    double maximumTorque = 0;
    double maximumAcceleration = 0;
    double maximumSelfEnergy = 0;
    for (std::size_t point = 0; point < reference.volumes.size(); ++point) {
        const auto& measured = current.volumes.at(point);
        const auto& expected = reference.volumes[point];
        const double magnitude = computeVectorLength(expected.forceNewtons);
        double radius = 0;
        for (auto corner : reference.field->fields->extents[point].cornersMeters) {
            radius = std::max(radius, computeVectorLength(subtractVectors(corner, expected.centroidMeters)));
        }
        const double difference = computeVectorLength(subtractVectors(measured.forceNewtons, expected.forceNewtons));
        maximumForce = std::max(maximumForce, difference / magnitude);
        maximumAcceleration = std::max(maximumAcceleration, difference / reference.field->massesKilograms[point]);
        const auto torqueDifference =
            subtractVectors(measured.torqueAboutCentroidNewtonMeters, expected.torqueAboutCentroidNewtonMeters);
        maximumTorque = std::max(maximumTorque, computeVectorLength(torqueDifference) / (radius * magnitude));
        maximumSelfEnergy =
            std::max(maximumSelfEnergy, std::abs(measured.selfEnergyJoules / expected.selfEnergyJoules - 1));
    }
    std::printf(
        "energy %.9g relative, force %.9g relative, acceleration %.9g m/s^2, torque %.9g scaled, self %.9g relative\n",
        current.potentialEnergyJoules / reference.potentialEnergyJoules - 1, maximumForce, maximumAcceleration,
        maximumTorque, maximumSelfEnergy);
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

inline void measure(const Fields& fields) {
    using Timer = std::chrono::steady_clock;
    const auto evaluate = [](const Fields& sources) {
        const auto start = Timer::now();
        auto candidate = motion::evaluateMotionGravity(sources);
        if (!candidate) {
            throw std::runtime_error(candidate.error().reason);
        }
        const auto elapsed = std::chrono::duration<double>(Timer::now() - start).count();
        std::printf("%zu sources, motion %.9g s, %.17g J\n", sources->extents.size(), elapsed,
                    candidate->mechanics.potentialEnergyJoules);
        return std::move(*candidate);
    };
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
    const auto middle = evaluate(displaced(fields, 0.0005));
    const auto final = evaluate(displaced(fields, 0.001));
    const double released = initial.mechanics.potentialEnergyJoules - final.mechanics.potentialEnergyJoules;
    const double reference = originalEnergy - verify(final);
    std::printf("work %.17g J, relative differences S05 %.9g, one panel %.9g, two panels %.9g\n", released,
                reference / released - 1, work(initial, final) / released - 1,
                (work(initial, middle) + work(middle, final)) / released - 1);
}
} // namespace derivean::simulation::test::motionGravityStudy
