#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// Shared gravity-aligned vertical fluted travertine mineral-curtain rib wave in [-1, +1] projected along the local
// spherical outward unit normal so Band A 3D stalactite drapery ribs & shading are strictly vertical at any latitude.
[[nodiscard]] inline double evaluateCarbonateCascadeCurtainFluteWave(
    const core::Vector3Double& queryWorldPositionMeters, const core::Vector3Double& radialUnitDirection,
    std::uint64_t planetSeed) noexcept {
    const double radialMeters = core::computeDotProduct(queryWorldPositionMeters, radialUnitDirection);
    const core::Vector3Double tangentialMeters =
        core::subtractVectors(queryWorldPositionMeters, core::scaleVector(radialUnitDirection, radialMeters));
    const core::Vector3Double stretchedBroad =
        core::addVectors(tangentialMeters, core::scaleVector(radialUnitDirection, radialMeters * 0.16));
    const core::Vector3Double stretchedFine =
        core::addVectors(tangentialMeters, core::scaleVector(radialUnitDirection, radialMeters * 0.12));
    const double broadCurtain = evaluateSmoothLatticeNoiseSigned(stretchedBroad, 11.5, planetSeed ^ 0x464C555431ULL);
    const double fineFlute = evaluateSmoothLatticeNoiseSigned(stretchedFine, 4.8, planetSeed ^ 0x464C555432ULL);
    return std::clamp(0.65 * broadCurtain + 0.35 * fineFlute, -1.0, 1.0);
}

// True 3D Band A Dual Contouring vertical fluted travertine mineral curtains and gentle rounded rimstone lip overhangs
// (< 0 outward drapery rib / lip, > 0 inward dripstone flute groove) strictly on steep waterfall dam faces.
// Strictly Nyquist-gated to Band A (< 6 m filter width), |delta| <= 1.2 m, |d(delta)/dy| <= 0.38, zero on flat pools.
[[nodiscard]] inline double evaluateCarbonateCascadeThreeDimensionalSignedDistanceDelta(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters) noexcept {
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double nyquistBandAGate = evaluateWavelengthNyquistWeight(12.5, safeFilterWidthMeters);
    if (!(nyquistBandAGate > 1.0e-4)) {
        return 0.0;
    }
    const double surfaceWindow =
        1.0 - evaluateHermiteSmoothStep(3.0, 9.5, std::abs(queryElevationMeters - macroSurfaceElevationMeters));
    if (!(surfaceWindow > 1.0e-4)) {
        return 0.0;
    }

    const core::Vector3Double unitDirection = sanitizeUnitDirectionVector(
        core::finitePosition(queryWorldPositionMeters) && core::computeVectorLength(queryWorldPositionMeters) > 1.0
            ? queryWorldPositionMeters
            : worldContext.unitDirection);
    const auto basis = buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4341534341444531ULL);
    const auto frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4341534341444532ULL);
    const CarbonateCascadePointSample pointSample =
        evaluateCarbonateCascadePoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);

    const double poolProtectionGate = 1.0 - evaluateHermiteSmoothStep(0.05, 0.30, pointSample.poolWaterMask);
    const double curtainWallGate = evaluateHermiteSmoothStep(0.18, 0.72, pointSample.damCurtainWallMask) *
                                   pointSample.corridorInteriorMask * poolProtectionGate;
    if (!(curtainWallGate > 1.0e-4)) {
        return 0.0;
    }

    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double rimElevationMeters = baseElevationMeters + pointSample.rimstoneLipElevationOffsetMeters;
    const double depthBelowRimMeters = std::clamp(rimElevationMeters - queryElevationMeters, 0.0, 10.0);

    // Subtle rounded travertine lip overhang & silky sculpted vertical calcite drapery pillows:
    // analytical vertical derivative strictly bounded by 0.32 * (2*pi / 11.5) = 0.175 <= 0.38.
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double overhangLipMeters = -0.32 * std::cos(twoPi * (depthBelowRimMeters / 11.5));
    const double fluteWave =
        evaluateCarbonateCascadeCurtainFluteWave(queryWorldPositionMeters, unitDirection, worldContext.planetSeed);
    const double flutedCurtainMeters = -0.44 * fluteWave;

    // Attenuate outward travertine drapery bulges along active water-worn spillways so solid rock never pokes through
    // the falling fluid sheet while dry fluted dam curtains retain full 3D stalactite drapery relief.
    const double spillwaySmoothingScale = 1.0 - 0.72 * std::clamp(pointSample.spillwayWaterfallMask, 0.0, 1.0);
    const double rawSignedDeltaMeters = (overhangLipMeters + flutedCurtainMeters) * spillwaySmoothingScale;
    return std::clamp(rawSignedDeltaMeters, -1.35, 1.35) * nyquistBandAGate * surfaceWindow * curtainWallGate;
}

} // namespace derivean::engine::terrainArchetypes::detail
