#include "post-impact-melt-transfer/fn/BuildPostImpactMeltTransferGeometry.hpp"
#include "post-impact-melt-transfer/fn/SamplePostImpactMeltTransfer.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

bool matches(double actual, double expected, double scale = 1.0) {
    return std::abs(actual - expected) <= 1e-12 * std::max(std::abs(expected), scale);
}

bool verifyBalance(const postImpact::PostImpactMeltTransferGeometry& geometry) {
    using postImpact::samplePostImpactMeltTransfer;
    const auto rest = samplePostImpactMeltTransfer(geometry, 0.0, 130.0);
    const auto released = samplePostImpactMeltTransfer(geometry, 1.0, 0.0);
    if (!rest || !released) return false;
    if (rest->surfaceOffsetsMeters != std::array{0.0, 0.0} || rest->pressureDropPascals != 0.0 ||
        rest->faceVelocityMetersPerSecond != 0.0 || rest->pressureImpulseNewtonSeconds != 0.0) return false;
    const auto quarter = samplePostImpactMeltTransfer(geometry, 1.0, released->periodSeconds / 4.0);
    const auto half = samplePostImpactMeltTransfer(geometry, 1.0, released->periodSeconds / 2.0);
    if (!quarter || !half) return false;

    const double firstArea = geometry.regionAreasSquareMeters[0];
    const double secondArea = geometry.regionAreasSquareMeters[1];
    const double reducedArea = firstArea * secondArea / (firstArea + secondArea);
    const double density = geometry.densityKilogramsPerCubicMeter;
    const double faceArea = geometry.referenceDepthMeters * geometry.edgeLengthMeters;
    const double effectiveMass = density * faceArea * geometry.centerDistanceMeters;
    const double initialEnergy = 0.5 * density * geometry.gravityMetersPerSecondSquared * reducedArea;
    const double expectedPeakVelocity = std::sqrt(2.0 * initialEnergy / effectiveMass);
    bool valid = matches(released->pressureDropPascals, density * geometry.gravityMetersPerSecondSquared) &&
        matches(released->surfaceOffsetsMeters[0] - released->surfaceOffsetsMeters[1], 1.0) &&
        matches(quarter->surfaceOffsetsMeters[0], 0.0) && matches(quarter->surfaceOffsetsMeters[1], 0.0) &&
        matches(quarter->faceVelocityMetersPerSecond, expectedPeakVelocity) &&
        matches(quarter->transferredMassKilograms, density * reducedArea) &&
        matches(half->surfaceOffsetsMeters[0], -released->surfaceOffsetsMeters[0]) &&
        matches(half->surfaceOffsetsMeters[1], -released->surfaceOffsetsMeters[1]) &&
        matches(half->transferredMassKilograms, 2.0 * density * reducedArea);
    for (double phase : {0.01, 0.125, 0.25, 0.375, 0.625, 0.875, 1.0, 8.0625}) {
        const auto elapsed = phase * released->periodSeconds;
        const auto motion = samplePostImpactMeltTransfer(geometry, 1.0, elapsed);
        const auto reversed = samplePostImpactMeltTransfer(geometry, -1.0, elapsed);
        if (!motion || !reversed) return false;
        const double totalMass = rest->liquidMassesKilograms[0] + rest->liquidMassesKilograms[1];
        const double totalEnthalpy = totalMass * geometry.specificEnthalpyJoulesPerKilogram;
        valid &= matches(motion->liquidMassesKilograms[0] + motion->liquidMassesKilograms[1], totalMass) &&
            matches(motion->liquidEnthalpiesJoules[0] + motion->liquidEnthalpiesJoules[1], totalEnthalpy) &&
            matches(motion->gravitationalEnergyJoules + motion->kineticEnergyJoules, initialEnergy) &&
            matches(motion->pressureImpulseNewtonSeconds, motion->faceMomentumKilogramMetersPerSecond,
                effectiveMass * expectedPeakVelocity) &&
            matches(motion->faceVelocityMetersPerSecond, -reversed->faceVelocityMetersPerSecond) &&
            matches(motion->transferredMassKilograms, -reversed->transferredMassKilograms, density * reducedArea);
    }
    return valid;
}

} // namespace

int runPostImpactMeltTransferTests() {
    using namespace postImpact;
    const auto planet = buildPostImpactMeltTransferGeometry();
    if (!planet) return 1;
    const auto& grid = postImpactPlanetGrid();
    const auto& edge = grid.edges.at(planet->edgeIndex);
    const bool realFace = planet->regions == std::array{edge.firstCellIndex, edge.secondCellIndex} &&
        planet->regionAreasSquareMeters == std::array{grid.cellAreasSquareMeters[edge.firstCellIndex],
            grid.cellAreasSquareMeters[edge.secondCellIndex]} &&
        planet->edgeLengthMeters == edge.edgeLengthMeters && planet->centerDistanceMeters == edge.centerDistanceMeters;
    auto unequal = *planet;
    unequal.regionAreasSquareMeters = {90.0, 240.0};
    unequal.referenceDepthMeters = 12.0;
    unequal.edgeLengthMeters = 5.0;
    unequal.centerDistanceMeters = 30.0;
    const bool balance = verifyBalance(unequal) && verifyBalance(*planet);
    const bool amplitudeGuard = !samplePostImpactMeltTransfer(unequal, 20.0, 0.0);
    std::printf("[planet melt transfer] actual face=%d balance and reversal=%d amplitude guard=%d\n",
        realFace, balance, amplitudeGuard);
    return realFace && balance && amplitudeGuard ? 0 : 1;
}

} // namespace derivean::simulation::test
