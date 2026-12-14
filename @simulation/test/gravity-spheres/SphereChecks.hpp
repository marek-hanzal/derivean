#pragma once
#include "SimulationTestSupport.hpp"
#include "gravity-spheres/GravitySpheres.hpp"
#include "gravity-spheres/ShapeReference.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include <format>

namespace derivean::simulation::test::gravitySpheres {
using gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

template <typename Result> Result checked(std::expected<Result, std::string> result, const std::string& inputs) {
    if (!result) {
        throw std::runtime_error(std::format("{} failed with {}", inputs, result.error()));
    }
    return std::move(*result);
}

inline void checkVector(int& failures, const std::string& inputs, world::Vector3Double actual,
                        world::Vector3Double expected, double tolerance, const char* unit) {
    const auto description = std::format("{} | actual ({}, {}, {}) expected ({}, {}, {}) {} | vector difference",
                                         inputs, actual.coordinateX, actual.coordinateY, actual.coordinateZ,
                                         expected.coordinateX, expected.coordinateY, expected.coordinateZ, unit);
    requireSimulationNear(failures, description.c_str(), computeVectorLength(subtractVectors(actual, expected)), 0,
                          tolerance, unit);
}

inline void checkSample(int& failures, const std::string& inputs, gravity::GravitySample actual,
                        gravity::GravitySample expected, double potentialTolerance, double accelerationTolerance) {
    requireSimulationNear(failures, inputs.c_str(), actual.potentialJoulesPerKilogram,
                          expected.potentialJoulesPerKilogram, potentialTolerance, "J/kg");
    checkVector(failures, inputs, actual.accelerationMetersPerSecondSquared,
                expected.accelerationMetersPerSecondSquared, accelerationTolerance, "m/s^2");
}

inline void checkDirection(int& failures, const std::string& inputs, world::Vector3Double actual,
                           world::Vector3Double expected, double angleTolerance) {
    const double angle =
        std::atan2(computeVectorLength(computeCrossProduct(actual, expected)), computeDotProduct(actual, expected));
    requireSimulationNear(failures, inputs.c_str(), angle, 0, angleTolerance, "rad");
}

inline void checkShape(int& failures, const std::string& inputs, Surface surface, double densityKilogramsPerCubicMeter,
                       world::Vector3Double positionMeters, gravity::GravitySample sample) {
    const auto coarse = shapeSample(surface, densityKilogramsPerCubicMeter, positionMeters, 4);
    const auto fine = shapeSample(surface, densityKilogramsPerCubicMeter, positionMeters, 8);
    checkSample(failures, inputs + " reference, 4 vs 8 panels", coarse, fine, 2e-7, 1e-11);
    checkSample(failures, inputs + " solver vs stored shape", sample, fine, 2e-6, 1e-10);
}

inline void checkInventory(int& failures, const std::string& inputs, std::span<const world::MaterialPointInput> points,
                           double expectedMassKilograms, double densityKilogramsPerCubicMeter,
                           world::Vector3Double centerMeters) {
    world::CompensatedSum mass;
    world::CompensatedSum volume;
    world::Vector3Double firstMoment{};
    double maximumDensityError = 0;
    for (const auto& point : points) {
        const double kilograms = world::componentMassKilograms(point.components);
        const double cubicMeters = materialVolumeCubicMeters(point.extent);
        accumulate(mass, kilograms);
        accumulate(volume, cubicMeters);
        firstMoment = addVectors(firstMoment,
                                 scaleVector(subtractVectors(volumeCentroid(point.extent), centerMeters), kilograms));
        maximumDensityError =
            std::max(maximumDensityError, std::abs(kilograms / cubicMeters - densityKilogramsPerCubicMeter));
    }
    const double expectedVolume = expectedMassKilograms / densityKilogramsPerCubicMeter;
    requireSimulationNear(failures, inputs.c_str(), combined(mass), expectedMassKilograms,
                          expectedMassKilograms * 1e-14, "kg");
    requireSimulationNear(failures, inputs.c_str(), combined(volume), expectedVolume, expectedVolume * 1e-14, "m^3");
    requireSimulationNear(failures, inputs.c_str(), maximumDensityError, 0, 1e-8, "kg/m^3");
    checkVector(failures, inputs + " centroid", addVectors(centerMeters, scaleVector(firstMoment, 1 / combined(mass))),
                centerMeters, 1e-8, "m");
}
} // namespace derivean::simulation::test::gravitySpheres
