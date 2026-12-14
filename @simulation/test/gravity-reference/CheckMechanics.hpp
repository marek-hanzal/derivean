#pragma once

#include "gravity-reference/ReferenceChecks.hpp"
#include "gravity/schema/GravityMechanics.hpp"

namespace derivean::simulation::test::gravityReference {

struct MechanicalBalance {
    Vector3Double forceNewtons;
    Vector3Double torqueNewtonMeters;
    Vector3Double torqueWithoutCouplesNewtonMeters;
};

inline std::size_t originalPoint(std::size_t point, Placement placement) {
    return placement == Placement::reordered ? 2 - point : point;
}

// The production contract applies a force at the reported position plus a free couple. Form both sums here
// in the planet frame, before applying the inverse rotation. No precomputed total participates.
inline MechanicalBalance checkMechanics(int& failures, const std::string& inputs, const DirectGravity& reference,
                                        Placement placement, const gravity::GravityMechanics& mechanics) {
    MechanicalBalance balance{};
    double mutualEnergyJoules = mechanics.potentialEnergyJoules;
    const auto center = place(reference.centerOfMassMeters, placement);
    for (std::size_t point = 0; point < mechanics.volumes.size(); ++point) {
        const auto index = originalPoint(point, placement);
        const auto label = std::format("{} body {} ", inputs, index);
        const auto& actual = mechanics.volumes[point];
        const auto& expected = reference.volumes[index];
        const auto lever = subtractVectors(actual.centroidMeters, center);
        const auto orbital = computeCrossProduct(lever, actual.forceNewtons);
        const auto torque = addVectors(orbital, actual.torqueAboutCentroidNewtonMeters);
        balance.forceNewtons = addVectors(balance.forceNewtons, actual.forceNewtons);
        balance.torqueNewtonMeters = addVectors(balance.torqueNewtonMeters, torque);
        balance.torqueWithoutCouplesNewtonMeters = addVectors(balance.torqueWithoutCouplesNewtonMeters, orbital);
        mutualEnergyJoules -= actual.selfEnergyJoules;
        checkVector(failures, label + "application point", actual.centroidMeters,
                    place(expected.centroidMeters, placement), 1e-12, "m");
        checkVector(failures, label + "force", originalDirection(actual.forceNewtons, placement), expected.forceNewtons,
                    1e-3, "N");
        checkVector(failures, label + "mean acceleration",
                    originalDirection(actual.meanAccelerationMetersPerSecondSquared, placement),
                    expected.meanAccelerationMetersPerSecondSquared, 1e-3 / reference.massesKilograms[index], "m/s^2");
        checkVector(failures, label + "mass times mean",
                    scaleVector(actual.meanAccelerationMetersPerSecondSquared, reference.massesKilograms[index]),
                    actual.forceNewtons, 1e-12, "N");
        checkVector(failures, label + "intrinsic couple",
                    originalDirection(actual.torqueAboutCentroidNewtonMeters, placement),
                    expected.torqueAboutCentroidNewtonMeters, 0.02, "N m");
        checkVector(failures, label + "about system center", originalDirection(torque, placement),
                    reference.torquesAboutSystemNewtonMeters[index], 0.121, "N m");
        requireSimulationNear(failures, (label + "self energy").c_str(), actual.selfEnergyJoules,
                              expected.selfEnergyJoules, 5e-5 * std::abs(expected.selfEnergyJoules), "J");
    }
    requireSimulationNear(failures, (inputs + " mutual energy").c_str(), mutualEnergyJoules,
                          reference.mutualEnergyJoules, 0.02, "J");
    requireSimulationNear(failures, (inputs + " total energy").c_str(), mechanics.potentialEnergyJoules,
                          reference.potentialEnergyJoules, 3.1, "J");
    checkVector(failures, inputs + " net force", originalDirection(balance.forceNewtons, placement), {}, 3e-11, "N");
    checkVector(failures, inputs + " net torque", originalDirection(balance.torqueNewtonMeters, placement), {}, 2e-9,
                "N m");
    // Omit only the couples, leaving the same nonzero forces at exactly the same application points.
    Vector3Double missingCouples{};
    for (const auto& volume : reference.volumes) {
        missingCouples = subtractVectors(missingCouples, volume.torqueAboutCentroidNewtonMeters);
    }
    checkVector(failures, inputs + " centroid forces alone",
                originalDirection(balance.torqueWithoutCouplesNewtonMeters, placement), missingCouples, 0.061, "N m");
    return balance;
}
} // namespace derivean::simulation::test::gravityReference
