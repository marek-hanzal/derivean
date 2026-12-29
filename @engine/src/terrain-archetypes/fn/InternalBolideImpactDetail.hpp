#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// Evaluates shock-fractured bedrock strata & rim-scarp overhang wave along steep crater walls and central peaks.
// Bounded vertical derivative <= 0.36 for clean QEF Dual Contouring stability.
[[nodiscard]] inline double evaluateBolideImpactShockScarpWave(double heightRelativeToRimMeters,
                                                               const core::Vector3Double& queryWorldPositionMeters,
                                                               std::uint64_t planetSeed) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double fractureDip =
        2.2 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 64.0, planetSeed ^ 0x424F4C4431ULL);
    const double strataCoordinate = heightRelativeToRimMeters + fractureDip;
    const double primaryLedge = std::sin(twoPi * (strataCoordinate / 14.5));
    const double blockJoint = evaluateSmoothLatticeNoiseSigned(
        core::Vector3Double{queryWorldPositionMeters.coordinateX, queryWorldPositionMeters.coordinateY * 0.35,
                            queryWorldPositionMeters.coordinateZ},
        16.0, planetSeed ^ 0x424F4C4432ULL);
    const double boulderCrag =
        evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 6.2, planetSeed ^ 0x424F4C4433ULL);
    return (0.62 * primaryLedge + 0.34 * boulderCrag) * (0.72 + 0.28 * blockJoint);
}

// Near-field Band A 3D Dual Contouring fractured rim-scarp ledges and central-peak shock crags.
// Strictly self-gated via evaluateThreeDimensionalFilterGate (zero beyond horizontalFilterWidthMeters >= 2.0 m)
// and inactive on smooth regolith crater floors.
[[nodiscard]] inline double evaluateBolideImpactThreeDimensionalSignedDistanceDelta(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters) noexcept {
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double nearFieldGate = evaluateThreeDimensionalFilterGate(safeFilterWidthMeters);
    if (!(nearFieldGate > 1.0e-4)) {
        return 0.0;
    }
    const double nyquistWeight = evaluateWavelengthNyquistWeight(14.5, safeFilterWidthMeters);
    if (!(nyquistWeight > 1.0e-4)) {
        return 0.0;
    }
    const double surfaceWindow =
        1.0 - evaluateHermiteSmoothStep(2.5, 8.5, std::abs(queryElevationMeters - macroSurfaceElevationMeters));
    if (!(surfaceWindow > 1.0e-4)) {
        return 0.0;
    }

    const core::Vector3Double unitDirection = sanitizeUnitDirectionVector(
        core::finitePosition(queryWorldPositionMeters) && core::computeVectorLength(queryWorldPositionMeters) > 1.0
            ? queryWorldPositionMeters
            : worldContext.unitDirection);
    const auto& frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ bolideImpactFrameSeedSalt);
    const BolideImpactPointSample pointSample =
        evaluateBolideImpactPoint(unitDirection, worldContext, safeFilterWidthMeters, frames);

    const double scarpGate =
        std::max({evaluateHermiteSmoothStep(0.24, 0.72, pointSample.rimScarpMask),
                  evaluateHermiteSmoothStep(0.22, 0.68, pointSample.centralUpliftMask),
                  0.65 * evaluateHermiteSmoothStep(0.45, 0.85, pointSample.radialRidgeCrestMask)}) *
        (1.0 - 0.85 * pointSample.craterFloorMask);
    if (!(scarpGate > 1.0e-4)) {
        return 0.0;
    }

    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double rimReferenceElevationMeters = baseElevationMeters + pointSample.rimReferenceElevationOffsetMeters;
    const double waveMeters = evaluateBolideImpactShockScarpWave(queryElevationMeters - rimReferenceElevationMeters,
                                                                 queryWorldPositionMeters, worldContext.planetSeed);
    return std::clamp(-1.75 * waveMeters, -1.85, 1.85) * nearFieldGate * nyquistWeight * surfaceWindow * scarpGate;
}

} // namespace derivean::engine::terrainArchetypes::detail
