#pragma once
#include "gravity-scaling/ScalingInputs.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <format>
#include <iostream>
#include <limits>
#include <string_view>

namespace derivean::simulation::test::gravityScaling {
using gravity::GravityMechanics;
using gravity::GravitySample;

inline void within(double error, double maximum, std::string_view quantity) {
    if (!std::isfinite(error) || !std::isfinite(maximum) || std::abs(error) > maximum) {
        throw std::runtime_error(std::format("{} error {} outside ±{}", quantity, error, maximum));
    }
}

inline double difference(Vector3Double first, Vector3Double second) {
    return computeVectorLength(subtractVectors(first, second));
}

inline void checkProbe(GravitySample expected, GravitySample actual, double tolerance) {
    const auto reference = expected.accelerationMetersPerSecondSquared;
    const auto measured = actual.accelerationMetersPerSecondSquared;
    const double angle = reference == measured
                             ? 0
                             : std::atan2(computeVectorLength(computeCrossProduct(reference, measured)),
                                          computeDotProduct(reference, measured));
    const double potential = actual.potentialJoulesPerKilogram - expected.potentialJoulesPerKilogram;
    const double magnitude = computeVectorLength(measured) - computeVectorLength(reference);
    std::cout << "probeDifferenceJoulesPerKilogram=" << potential
              << " magnitudeDifferenceMetersPerSecondSquared=" << magnitude << " directionRadians=" << angle << '\n';
    within(potential, tolerance * std::abs(expected.potentialJoulesPerKilogram), "probe potential J/kg");
    within(difference(measured, reference), tolerance * computeVectorLength(reference), "probe vector m/s^2");
}

struct VectorTotal {
    world::CompensatedSum first, second, third;
};

inline void add(VectorTotal& total, Vector3Double vector) {
    accumulate(total.first, vector.coordinateX);
    accumulate(total.second, vector.coordinateY);
    accumulate(total.third, vector.coordinateZ);
}

inline Vector3Double value(const VectorTotal& total) {
    return {combined(total.first), combined(total.second), combined(total.third)};
}

inline double massKilograms(const gravity::GravityView& field) {
    world::CompensatedSum mass;
    for (double kilograms : field->massesKilograms) {
        accumulate(mass, kilograms);
    }
    return combined(mass);
}

inline void checkBalance(const GravityMechanics& result, const gravity::GravityView& field) {
    if (result.field != field || field->massesKilograms.size() != field->fields->extents.size() ||
        result.volumes.size() != field->fields->extents.size() || !std::isfinite(result.potentialEnergyJoules) ||
        result.potentialEnergyJoules >= 0) {
        throw std::runtime_error("Mismatched mechanical outputs or invalid binding energy");
    }
    VectorTotal firstMoment;
    for (std::size_t point = 0; point < result.volumes.size(); ++point) {
        const auto& volume = result.volumes[point];
        const auto& fields = *field->fields;
        const double mass = field->massesKilograms.at(point);
        if (volume.centroidMeters != volumeCentroid(fields.extents[point]) ||
            mass != fields.components.at(point).kilograms || !std::isfinite(volume.selfEnergyJoules) ||
            volume.selfEnergyJoules >= 0 || fields.internalEnergyJoules[point] != 0 ||
            fields.momentumKilogramMetersPerSecond[point] != Vector3Double{}) {
            throw std::runtime_error("Invalid inventory or resultant at point " + std::to_string(point));
        }
        within(difference(volume.meanAccelerationMetersPerSecondSquared, scaleVector(volume.forceNewtons, 1 / mass)),
               1e-14, "mean acceleration m/s^2");
        add(firstMoment, scaleVector(volume.centroidMeters, mass));
    }
    const auto center = scaleVector(value(firstMoment), 1 / massKilograms(field));
    VectorTotal forces, moments;
    double forceScale = 0;
    double torqueScale = 0;
    for (const auto& volume : result.volumes) {
        const auto lever = subtractVectors(volume.centroidMeters, center);
        add(forces, volume.forceNewtons);
        add(moments, computeCrossProduct(lever, volume.forceNewtons));
        add(moments, volume.torqueAboutCentroidNewtonMeters);
        forceScale += computeVectorLength(volume.forceNewtons);
        torqueScale += computeVectorLength(lever) * computeVectorLength(volume.forceNewtons) +
                       computeVectorLength(volume.torqueAboutCentroidNewtonMeters);
    }
    const double netForce = computeVectorLength(value(forces));
    const double netTorque = computeVectorLength(value(moments));
    constexpr double allowance = 256 * std::numeric_limits<double>::epsilon();
    std::cout << "energyJoules=" << result.potentialEnergyJoules << " netNewtons=" << netForce
              << " netNewtonMeters=" << netTorque << " forceLimit=" << allowance * forceScale
              << " torqueLimit=" << allowance * torqueScale << '\n';
    within(netForce, allowance * forceScale, "net force N");
    within(netTorque, allowance * torqueScale, "net torque N m");
}

struct DifferenceSummary {
    double forceNewtons{};
    double torqueNewtonMeters{};
    double peakNewtons{};
    double forceSquared{};
    double referenceSquared{};
};

inline void include(DifferenceSummary& differences, Vector3Double referenceForce, Vector3Double referenceTorque,
                    Vector3Double force, Vector3Double torque) {
    const double forceError = difference(referenceForce, force);
    const double torqueError = difference(referenceTorque, torque);
    if (!std::isfinite(forceError) || !std::isfinite(torqueError)) {
        throw std::runtime_error("Non-finite force or moment difference");
    }
    differences.forceNewtons = std::max(differences.forceNewtons, forceError);
    differences.torqueNewtonMeters = std::max(differences.torqueNewtonMeters, torqueError);
    differences.peakNewtons = std::max(differences.peakNewtons, computeVectorLength(referenceForce));
    differences.forceSquared += forceError * forceError;
    differences.referenceSquared += computeVectorLengthSquared(referenceForce);
}

inline void checkDifferences(const DifferenceSummary& differences, double energyDifference, double widthMeters,
                             double tolerance) {
    const double relativeForce = differences.forceNewtons / differences.peakNewtons;
    const double scaledTorque = differences.torqueNewtonMeters / (differences.peakNewtons * widthMeters);
    std::cout << "maximumNewtons=" << differences.forceNewtons
              << " maximumNewtonMeters=" << differences.torqueNewtonMeters << " forceOverPeak=" << relativeForce
              << " torqueOverPeakTimesWidth=" << scaledTorque
              << " forceNormRatio=" << std::sqrt(differences.forceSquared / differences.referenceSquared)
              << " relativeEnergy=" << energyDifference << '\n';
    within(relativeForce, tolerance, "maximum force / peak N");
    within(scaledTorque, tolerance, "maximum moment / (peak N times cell width)");
    within(energyDifference, tolerance, "relative binding energy");
}

inline void checkVolumes(const GravityMechanics& expected, const GravityMechanics& actual, double widthMeters,
                         Change change, double tolerance) {
    const auto transform = [&](Vector3Double vector) {
        return change == Change::rotated ? turn(vector) : vector;
    };
    if (expected.volumes.size() != actual.volumes.size()) {
        throw std::runtime_error("Mechanical comparison changed the number of sources");
    }
    DifferenceSummary differences;
    for (std::size_t point = 0; point < expected.volumes.size(); ++point) {
        const std::size_t index = change == Change::reversed ? expected.volumes.size() - 1 - point : point;
        const auto& reference = expected.volumes[point];
        const auto& volume = actual.volumes.at(index);
        if (expected.field->massesKilograms[point] != actual.field->massesKilograms[index]) {
            throw std::runtime_error("Source mass changed under coordinate or storage transform");
        }
        if (tolerance == 0 &&
            volume.meanAccelerationMetersPerSecondSquared != reference.meanAccelerationMetersPerSecondSquared) {
            throw std::runtime_error("Index rebuild changed mean acceleration at point " + std::to_string(point));
        }
        within(difference(position(reference.centroidMeters, change), volume.centroidMeters), tolerance == 0 ? 0 : 1e-8,
               "application point m");
        within((volume.selfEnergyJoules - reference.selfEnergyJoules) / reference.selfEnergyJoules,
               std::min(tolerance, 1e-10), "relative self energy");
        include(differences, transform(reference.forceNewtons), transform(reference.torqueAboutCentroidNewtonMeters),
                volume.forceNewtons, volume.torqueAboutCentroidNewtonMeters);
    }
    checkDifferences(differences,
                     (actual.potentialEnergyJoules - expected.potentialEnergyJoules) / expected.potentialEnergyJoules,
                     widthMeters, tolerance);
}
} // namespace derivean::simulation::test::gravityScaling
