#pragma once
#include "gravity-scaling/CubeReference.hpp"
#include "gravity-scaling/ScalingChecks.hpp"

namespace derivean::simulation::test::gravityScaling {
inline CubeResult cubeResult(const GravityMechanics& mechanics, std::size_t cube, const CubeResult& reference) {
    CubeResult result{reference.centerMeters, 0, {}, {}};
    for (std::size_t point = 6 * cube; point < 6 * cube + 6; ++point) {
        const auto& volume = mechanics.volumes.at(point);
        const auto lever = subtractVectors(volume.centroidMeters, reference.centerMeters);
        result.massKilograms += mechanics.field->massesKilograms.at(point);
        result.forceNewtons = addVectors(result.forceNewtons, volume.forceNewtons);
        const auto torque =
            addVectors(computeCrossProduct(lever, volume.forceNewtons), volume.torqueAboutCentroidNewtonMeters);
        result.torqueNewtonMeters = addVectors(result.torqueNewtonMeters, torque);
    }
    within(result.massKilograms - reference.massKilograms, 0, "cube mass kg");
    return result;
}

inline CubeReference refinedReference(const world::MaterialFields& fields, double widthMeters) {
    // Signed bracket of Seidov and Skvirsky (32), divided into units G M^2 / width.
    const auto self = differenceMean({0, 0, 0}, integrationNodes(4));
    within(-0.5 * self.inverseDistance + 0.941156322194830, 1e-11, "dimensionless cube self energy");
    const auto coarse = cubeReference(fields, widthMeters, 2);
    auto fine = cubeReference(fields, widthMeters, 4);
    std::cout << "refinement ";
    checkProbe(fine.probe, coarse.probe, 1e-9);
    DifferenceSummary differences;
    for (std::size_t index = 0; index < fine.cubes.size(); ++index) {
        const auto& reference = fine.cubes[index];
        const auto& cube = coarse.cubes[index];
        include(differences, reference.forceNewtons, reference.torqueNewtonMeters, cube.forceNewtons,
                cube.torqueNewtonMeters);
    }
    checkDifferences(differences, (coarse.energyJoules - fine.energyJoules) / fine.energyJoules, widthMeters, 1e-8);
    return fine;
}

inline void checkCubes(const CubeReference& reference, const GravityMechanics& mechanics, double widthMeters) {
    DifferenceSummary differences;
    for (std::size_t index = 0; index < reference.cubes.size(); ++index) {
        const auto& expected = reference.cubes[index];
        const auto cube = cubeResult(mechanics, index, expected);
        include(differences, expected.forceNewtons, expected.torqueNewtonMeters, cube.forceNewtons,
                cube.torqueNewtonMeters);
    }
    std::cout << "whole cubes ";
    checkDifferences(differences, (mechanics.potentialEnergyJoules - reference.energyJoules) / reference.energyJoules,
                     widthMeters, 1e-4);
}

inline void checkResponse(const CubeReference& before, const CubeReference& after, const GravityMechanics& original,
                          const GravityMechanics& changed) {
    const auto last = before.cubes.size() - 1;
    const auto& target = before.cubes.back();
    const auto& updated = after.cubes.at(last);
    if (target.centerMeters != updated.centerMeters || target.massKilograms != updated.massKilograms ||
        massKilograms(original.field) != massKilograms(changed.field)) {
        throw std::runtime_error("Local exchange changed total mass or the distant receiver");
    }
    const auto remote = cubeResult(original, last, target);
    const auto moved = cubeResult(changed, last, updated);
    const auto expected = subtractVectors(updated.forceNewtons, target.forceNewtons);
    const auto response = subtractVectors(moved.forceNewtons, remote.forceNewtons);
    const double energyChange = changed.potentialEnergyJoules - original.potentialEnergyJoules;
    const double expectedChange = after.energyJoules - before.energyJoules;
    const double relativeError = difference(response, expected) / computeVectorLength(expected);
    std::cout << "remoteChangeNewtons=" << computeVectorLength(response)
              << " expectedNewtons=" << computeVectorLength(expected) << " relativeResponseError=" << relativeError
              << " energyChangeJoules=" << energyChange << " expectedJoules=" << expectedChange << '\n';
    within(relativeError, 0.01, "relative distant force change");
    within((energyChange - expectedChange) / expectedChange, 0.01, "relative binding energy change");
}
} // namespace derivean::simulation::test::gravityScaling
