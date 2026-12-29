#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// True 3D Band A fractured crystalline rock-cliff buttresses & heavily warped irregular ledges for Dual Contouring
// (gated off smooth valley floors and free of periodic horizontal zebra stripes).
[[nodiscard]] inline double evaluateOrogenicThreeDimensionalSignedDistanceDelta(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double nyquistWeight =
        1.0 - evaluateHermiteSmoothStep(1.2, 5.5, sanitizeNonNegativeDouble(horizontalFilterWidthMeters));
    if (!(nyquistWeight > 1.0e-4)) {
        return 0.0;
    }
    const double surfaceWindow =
        1.0 - evaluateHermiteSmoothStep(1.5, 6.0, std::abs(queryElevationMeters - macroSurfaceElevationMeters));
    if (!(surfaceWindow > 1.0e-4)) {
        return 0.0;
    }
    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double cliffElevationGate =
        evaluateHermiteSmoothStep(baseElevationMeters - 40.0, baseElevationMeters + 220.0, macroSurfaceElevationMeters);
    if (!(cliffElevationGate > 1.0e-4)) {
        return 0.0;
    }
    const auto& rotationBasis = buildGlobalSeededRotationBasis(worldContext.planetSeed);
    const double coordinateAlongX = core::computeDotProduct(queryWorldPositionMeters, rotationBasis[0U]);
    const double coordinateAlongY = core::computeDotProduct(queryWorldPositionMeters, rotationBasis[1U]);
    const double coordinateAlongZ = core::computeDotProduct(queryWorldPositionMeters, rotationBasis[2U]);
    const double warpOffset = 7.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 26.0,
                                                                     worldContext.planetSeed ^ 0x4C45444731ULL);
    const double dippingLedgeCoordinate =
        queryElevationMeters + 0.34 * coordinateAlongX - 0.16 * coordinateAlongZ + warpOffset;
    const double primaryLedgePhase = twoPi * (dippingLedgeCoordinate / 24.0);
    const double ledgeStep = std::sin(primaryLedgePhase) + 0.30 * std::sin(2.0 * primaryLedgePhase + 0.5);
    const double cragCoarse =
        evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 14.0, worldContext.planetSeed ^ 0x4352414731ULL);
    const double cragFine =
        evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 4.8, worldContext.planetSeed ^ 0x4352414732ULL);
    const double buttressMask =
        0.55 + 0.45 * evaluateSmoothLatticeNoiseSigned(
                          core::Vector3Double{coordinateAlongZ, coordinateAlongY * 0.25, coordinateAlongX}, 26.0,
                          worldContext.planetSeed ^ 0x5249425331ULL);
    const double rawDeltaMeters = (0.52 * ledgeStep + 1.55 * cragCoarse + 0.65 * cragFine) * buttressMask;
    return std::clamp(rawDeltaMeters, -3.6, 3.6) * nyquistWeight * surfaceWindow * cliffElevationGate;
}

} // namespace derivean::engine::terrainArchetypes::detail
