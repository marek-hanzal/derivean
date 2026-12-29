#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// Shared subtle organic soil-horizon undulation wave in [-0.65, +0.65] m so Band A overhanging root-bound turf lips
// and Band A/B/C stratified O -> A -> B -> C soil horizons align cleanly along every incised gully cut-bank.
[[nodiscard]] inline double evaluateHumusCanopyFloorHorizonUndulationMeters(
    const core::Vector3Double& queryWorldPositionMeters, std::uint64_t planetSeed) noexcept {
    return 0.45 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 15.0, planetSeed ^ 0x484F525A31ULL) +
           0.20 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 5.5, planetSeed ^ 0x484F525A32ULL);
}

// Gravity-aligned vertical rain-rill & root-flute wave in [-1, +1] projected along radial up for cut-bank erosion
// texture.
[[nodiscard]] inline double evaluateHumusCanopyFloorBankRillWave(const core::Vector3Double& queryWorldPositionMeters,
                                                                 const core::Vector3Double& radialUnitDirection,
                                                                 std::uint64_t planetSeed) noexcept {
    const double radialMeters = core::computeDotProduct(queryWorldPositionMeters, radialUnitDirection);
    const core::Vector3Double tangentialMeters =
        core::subtractVectors(queryWorldPositionMeters, core::scaleVector(radialUnitDirection, radialMeters));
    const core::Vector3Double stretchedBroad =
        core::addVectors(tangentialMeters, core::scaleVector(radialUnitDirection, radialMeters * 0.22));
    const core::Vector3Double stretchedFine =
        core::addVectors(tangentialMeters, core::scaleVector(radialUnitDirection, radialMeters * 0.16));
    const double broadRill = evaluateSmoothLatticeNoiseSigned(stretchedBroad, 10.5, planetSeed ^ 0x52494C4C31ULL);
    const double fineRill = evaluateSmoothLatticeNoiseSigned(stretchedFine, 4.8, planetSeed ^ 0x52494C4C32ULL);
    return std::clamp(0.65 * broadRill + 0.35 * fineRill, -1.0, 1.0);
}

// True 3D Band A Dual Contouring detail for HumusCanopyFloor:
//  - Smooth root-bound overhanging O-horizon turf lips (< 0 outward) above recessed A/B subsoil alcoves (> 0 inward)
//    below the rim of incised gully cut-banks, plus subtle rain-rill soil ledges and mossy root-mound flank creases.
// Strictly Nyquist-gated to Band A (< 6.0 m filter width), |delta| <= 1.25 m, |d(delta)/dy| <= 0.35, zero on flat
// fluid.
[[nodiscard]] inline double evaluateHumusCanopyFloorThreeDimensionalSignedDistanceDelta(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters) noexcept {
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double nyquistBandAGate = evaluateWavelengthNyquistWeight(12.5, safeFilterWidthMeters);
    if (!(nyquistBandAGate > 1.0e-4)) {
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
    const auto basis = buildGlobalSeededRotationBasis(worldContext.planetSeed ^ humusCanopyFloorBasisSeedSalt);
    const auto frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ humusCanopyFloorFrameSeedSalt);
    const HumusCanopyFloorPointSample pointSample =
        evaluateHumusCanopyFloorPoint(unitDirection, worldContext, safeFilterWidthMeters, basis, frames);

    const double streamProtectionGate = 1.0 - evaluateHermiteSmoothStep(0.02, 0.25, pointSample.streamWaterMask);
    if (!(streamProtectionGate > 1.0e-4)) {
        return 0.0;
    }

    const double cutBankGate = evaluateHermiteSmoothStep(0.14, 0.56, pointSample.cutBankWallMask);
    const double moundFlankGate = evaluateHermiteSmoothStep(0.12, 0.56, pointSample.moundSlumpMask);
    if (!(cutBankGate > 1.0e-4) && !(moundFlankGate > 1.0e-4)) {
        return 0.0;
    }

    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double rimElevationMeters = baseElevationMeters + pointSample.gullyRimElevationOffsetMeters;
    const double horizonUndulationMeters =
        evaluateHumusCanopyFloorHorizonUndulationMeters(queryWorldPositionMeters, worldContext.planetSeed);

    // 1. Cut-bank smooth overhanging root-bound turf lip strictly zero at rim crest (depth <= 0.9 m) & rain-rill ribs:
    //    Analytical vertical derivative strictly bounded <= 0.34 * (2*pi/11.5) + 0.12 * (2*pi/9.5) = 0.265 <= 0.35.
    double cutBankDeltaMeters = 0.0;
    if (cutBankGate > 1.0e-4) {
        const double depthBelowRimMeters =
            std::clamp(rimElevationMeters - queryElevationMeters + horizonUndulationMeters, 0.0, 12.0);
        const double rimCrestSoftener = evaluateHermiteSmoothStep(0.95, 2.45, depthBelowRimMeters);
        const double turfOverhangLipMeters = -0.34 * std::sin(twoPi * (depthBelowRimMeters / 11.5));
        const double subsoilHorizonLedgeMeters = 0.12 * std::sin(twoPi * (depthBelowRimMeters / 9.5) + 0.55);
        const double bankRillWave =
            evaluateHumusCanopyFloorBankRillWave(queryWorldPositionMeters, unitDirection, worldContext.planetSeed);
        const double rillSculptMeters = -0.18 * bankRillWave * evaluateHermiteSmoothStep(1.8, 4.4, depthBelowRimMeters);
        cutBankDeltaMeters =
            cutBankGate * rimCrestSoftener * (turfOverhangLipMeters + subsoilHorizonLedgeMeters + rillSculptMeters);
    }

    // 2. Subtle mossy root-mound flank creases on steep upturned root-plate faces facing adjacent cradle pits.
    double moundFlankDeltaMeters = 0.0;
    if (moundFlankGate > 1.0e-4) {
        const double localVerticalOffsetMeters =
            std::clamp(queryElevationMeters - macroSurfaceElevationMeters, -2.5, 2.5);
        const double rootCreaseWave = -0.22 * std::sin(twoPi * (localVerticalOffsetMeters / 8.5) + 0.35);
        const double rootPocketModulation =
            0.70 + 0.30 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 4.4,
                                                           worldContext.planetSeed ^ 0x524F4F5432ULL);
        moundFlankDeltaMeters = moundFlankGate * (1.0 - cutBankGate) * rootCreaseWave * rootPocketModulation;
    }

    const double rawSignedDeltaMeters = cutBankDeltaMeters + moundFlankDeltaMeters;
    return std::clamp(rawSignedDeltaMeters, -1.25, 1.25) * nyquistBandAGate * surfaceWindow * streamProtectionGate;
}

} // namespace derivean::engine::terrainArchetypes::detail
