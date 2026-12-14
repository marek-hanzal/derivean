#pragma once
#include "gravity-spheres/SphereChecks.hpp"

namespace derivean::simulation::test::gravitySpheres {
inline void checkTurn(int& failures, const std::string& inputs, std::span<const world::MaterialPointInput> original,
                      std::span<const world::MaterialPointInput> moved, bool moveBoth) {
    if (original.size() != moved.size() || original.size() != 40) {
        throw std::runtime_error(inputs + " expected two groups of 20 tetrahedra");
    }
    for (std::size_t index = 0; index < original.size(); ++index) {
        const auto& before = original[index];
        const auto& after = moved[index];
        auto expected = before.extent.cornersMeters;
        if (moveBoth || index >= original.size() / 2) {
            for (auto& corner : expected) {
                const auto horizontal = computeCrossProduct(world::Vector3Double{0, 0, 1}, corner);
                corner = {horizontal.coordinateX, horizontal.coordinateY, corner.coordinateZ};
            }
        }
        requireSimulationCondition(
            failures,
            expected == after.extent.cornersMeters && before.components == after.components &&
                before.internalEnergyJoules == after.internalEnergyJoules &&
                before.momentumKilogramMetersPerSecond == after.momentumKilogramMetersPerSecond,
            std::format("{} point {} exact rigid motion with unchanged inventory", inputs, index).c_str());
    }
}

inline double ironDensity() {
    const auto state = thermodynamics::evaluateAtPressureAndTemperature(
        std::array{world::ComponentMass{thermodynamics::ironComponent, 1}}, std::array{thermodynamics::ironLaw()},
        ironPressurePascals, ironTemperatureKelvin);
    if (!state) {
        throw std::runtime_error(state.error().reason);
    }
    return 1 / state->volumeCubicMeters;
}

inline void checkThermalInventory(int& failures, const std::string& inputs, const world::MaterialFields& fields) {
    for (std::size_t index = 0; index < fields.extents.size(); ++index) {
        const double volume = materialVolumeCubicMeters(fields.extents[index]);
        const auto state = thermodynamics::recoverFromVolumeAndEnergy(pointComponents(fields, index),
                                                                      std::array{thermodynamics::ironLaw()}, volume,
                                                                      fields.internalEnergyJoules[index]);
        const auto point = std::format("{} point {} volume {} m^3", inputs, index, volume);
        if (!state) {
            throw std::runtime_error(point + " " + state.error().reason);
        }
        requireSimulationNear(failures, point.c_str(), state->pressurePascals, ironPressurePascals, 1, "Pa");
        requireSimulationNear(failures, point.c_str(), state->temperatureKelvin, ironTemperatureKelvin, 1e-6, "K");
    }
}

inline world::Vector3Double totalForce(std::span<const gravity::VolumeGravity> volumes) {
    world::Vector3Double total{};
    for (const auto& volume : volumes) {
        total = addVectors(total, volume.forceNewtons);
    }
    return total;
}

struct PairReference {
    world::Vector3Double forceOnNegativeNewtons;
    world::Vector3Double forceOnPositiveNewtons;
    double mutualEnergyJoules;
};

inline PairReference pairReference(Surface facets, double density, unsigned panels) {
    const auto half = facets.size() / 2;
    const auto negative = facets.first(half);
    const auto positive = facets.last(half);
    const auto first = integrateBoundary(negative, positive, density, panels);
    const auto second = integrateBoundary(positive, negative, density, panels);
    return {first.forceNewtons, second.forceNewtons, (first.dilationJoules + second.dilationJoules) / 5};
}

struct PairReading {
    gravity::GravitySample sample;
    world::Vector3Double forceOnNegativeNewtons;
    gravity::GravityMechanics mechanics;
    double mutualEnergyJoules;
};

inline PairReading checkPair(int& failures, const std::string& inputs,
                             std::span<const world::MaterialPointInput> points, world::Vector3Double negativeCenter,
                             world::Vector3Double positiveCenter) {
    const auto matter = checked(world::makeMatterView(points, 1, sphereLayout()), inputs);
    const auto field = checked(gravity::assembleGravityField(matter->fields), inputs);
    const auto density = ironDensity();
    const auto mass = density * std::numbers::pi * offsetMeters * offsetMeters * offsetMeters / 6;
    const auto half = points.size() / 2;
    checkInventory(failures, inputs + " negative", points.first(half), mass, density, negativeCenter);
    checkInventory(failures, inputs + " positive", points.last(half), mass, density, positiveCenter);
    checkThermalInventory(failures, inputs, *matter->fields);
    const auto sample = checked(gravityAt(field, probeMeters), inputs + " probe");
    const auto facets = boundary(matter->fields->extents, Shape::solid);
    checkShape(failures, inputs, facets, density, probeMeters, sample);
    const double strength = newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * mass;
    gravity::GravitySample ideal{};
    for (auto center : {negativeCenter, positiveCenter}) {
        const auto displacement = subtractVectors(center, probeMeters);
        const double distance = computeVectorLength(displacement);
        ideal.potentialJoulesPerKilogram -= strength / distance;
        ideal.accelerationMetersPerSecondSquared =
            addVectors(ideal.accelerationMetersPerSecondSquared,
                       scaleVector(displacement, strength / (distance * distance * distance)));
    }
    checkSample(failures, inputs + " vs smooth", sample, ideal, 45, 3e-4);
    checkDirection(failures, inputs + " probe direction", sample.accelerationMetersPerSecondSquared,
                   ideal.accelerationMetersPerSecondSquared, 2e-4);

    auto mechanics = checked(gravityMechanics(field), inputs + " mechanics");
    const auto volumes = std::span(mechanics.volumes);
    const auto first = totalForce(volumes.first(half));
    const auto second = totalForce(volumes.last(half));
    const auto separation = subtractVectors(positiveCenter, negativeCenter);
    const double smoothForce = strength * mass / computeVectorLengthSquared(separation);
    const auto expected = scaleVector(normalizeVector(separation), smoothForce);
    const double tolerance = smoothForce * (computeDotProduct(negativeCenter, positiveCenter) == 0 ? 5e-4 : 4e-5);
    checkVector(failures, inputs + " negative vs smooth", first, expected, tolerance, "N");
    checkVector(failures, inputs + " positive vs smooth", second, scaleVector(expected, -1), tolerance, "N");
    checkVector(failures, inputs + " total", addVectors(first, second), {}, 2e7, "N");

    const auto reference = pairReference(facets, density, 1);
    checkVector(failures, inputs + " negative vs shape", first, reference.forceOnNegativeNewtons, 2e-6 * smoothForce,
                "N");
    checkVector(failures, inputs + " positive vs shape", second, reference.forceOnPositiveNewtons, 2e-6 * smoothForce,
                "N");
    return {sample, first, std::move(mechanics), reference.mutualEnergyJoules};
}

inline void checkIronPairs(int& failures) {
    constexpr world::Vector3Double negativeX{-offsetMeters, 0, 0};
    constexpr world::Vector3Double positiveX{offsetMeters, 0, 0};
    constexpr world::Vector3Double negativeY{0, -offsetMeters, 0};
    constexpr world::Vector3Double positiveY{0, offsetMeters, 0};
    const auto original = ironSpheres(Configuration::alongX);
    const auto turned = ironSpheres(Configuration::alongY);
    const auto moved = ironSpheres(Configuration::movePositiveOnly);
    checkTurn(failures, "X to Y", original, turned, true);
    checkTurn(failures, "move +X to +Y", original, moved, false);
    const auto alongX = checkPair(failures, "iron X", original, negativeX, positiveX);
    const auto alongY = checkPair(failures, "iron Y", turned, negativeY, positiveY);
    const auto displaced = checkPair(failures, "iron -X +Y", moved, negativeX, positiveY);
    const auto acceleration = alongX.sample.accelerationMetersPerSecondSquared;
    checkSample(failures, "exchange X and Y", alongY.sample,
                {alongX.sample.potentialJoulesPerKilogram, {acceleration.coordinateY, acceleration.coordinateX, 0}},
                2e-6, 1e-10);
    requireSimulationNear(failures, "unchanged probe magnitude",
                          computeVectorLength(alongY.sample.accelerationMetersPerSecondSquared),
                          computeVectorLength(acceleration), 1e-10, "m/s^2");
    const double originalEnergy = alongX.mechanics.potentialEnergyJoules;
    requireSimulationNear(failures, "rigid rotation", alongY.mechanics.potentialEnergyJoules, originalEnergy,
                          1e-9 * std::abs(originalEnergy), "J");
    for (std::size_t index = 0; index < original.size(); ++index) {
        const double selfEnergy = alongX.mechanics.volumes[index].selfEnergyJoules;
        requireSimulationNear(failures, std::format("rigid rotation, point {} self energy", index).c_str(),
                              alongY.mechanics.volumes[index].selfEnergyJoules, selfEnergy, 1e-9 * std::abs(selfEnergy),
                              "J");
    }
    const double originalForce = computeVectorLength(alongX.forceOnNegativeNewtons);
    requireSimulationNear(failures, "move +X to +Y, change of northward force on -X",
                          displaced.forceOnNegativeNewtons.coordinateY - alongX.forceOnNegativeNewtons.coordinateY,
                          std::sqrt(2.0) * originalForce, 1e-3 * originalForce, "N");
    const auto change = displaced.mutualEnergyJoules - alongX.mutualEnergyJoules;
    requireSimulationNear(failures, "imposed displacement, gravitational energy change",
                          displaced.mechanics.potentialEnergyJoules - originalEnergy, change, 2e-6 * std::abs(change),
                          "J");
}
} // namespace derivean::simulation::test::gravitySpheres
