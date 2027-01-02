#pragma once

#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::engine::test::detail {

// Verifies physical horizontal-filter self-gating:
// 1. Macro landforms retain full-height macro silhouette out to the 524+ km planetary horizon (never attenuated toward
// 0).
// 2. 3D Band A overhangs self-gate strictly to 0.0f beyond horizontalFilterWidthMeters >= 2.0 m.
[[nodiscard]] inline bool verifyArchetypeLodContextSelfGating() {
    using namespace terrainArchetypes;

    // 1. Orogenic mountain ridge: macro silhouette height persists at 524 km (4,096 m filter) without collapsing.
    WorldArchetypeContext alpineContext{};
    alpineContext.unitDirection = core::normalizeVector(core::Vector3Double{0.52, 0.47, 0.71});
    alpineContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    alpineContext.elevationMeters = 3'400.0;
    alpineContext.worldPositionMeters = makeRadialQueryPosition(alpineContext, 0.0);
    alpineContext.surfaceTemperatureKelvin = 274.0;
    alpineContext.budykoAridityIndex = 1.2;
    alpineContext.localSlopeGradient = 0.78;
    alpineContext.crustalTotalThicknessMeters = 48'000.0;
    alpineContext.signedConvergencePerSecond = 1.5e-14;
    alpineContext.strainRatePerSecond = 1.5e-14;
    alpineContext.brittleDamage = 0.45;
    alpineContext.planetSeed = 42U;
    alpineContext.columnIndex = 7U;

    const RegionalArchetypeWeights alpineWeights = evaluateRegionalArchetype(alpineContext);
    const ArchetypeLandCornerElevationSample nearAlpine = evaluateArchetypeLandCornerElevationSample(
        alpineContext.unitDirection, alpineContext, alpineWeights, 1.0, 0.25);
    const ArchetypeLandCornerElevationSample horizonAlpine = evaluateArchetypeLandCornerElevationSample(
        alpineContext.unitDirection, alpineContext, alpineWeights, 1.0, 4'096.0);
    const double nearAlpineElevation = nearAlpine.solidBedElevationMeters;
    const double horizonAlpineElevation = horizonAlpine.solidBedElevationMeters;
    const bool macroHeightPreservedToHorizon =
        alpineWeights.primaryIdentifier == ArchetypeIdentifier::OrogenicFoldBelt && nearAlpine.valid &&
        horizonAlpine.valid && horizonAlpineElevation > 2'000.0 && nearAlpineElevation > 2'000.0 &&
        horizonAlpine.threeDimensionalDetailAmplitudeMeters == 0.0f;

    // 2. Stratified canyon cliff: 3D overhang detail self-gates strictly to 0 at >= 2.0 m filter width.
    WorldArchetypeContext canyonContext{};
    canyonContext.unitDirection = core::normalizeVector(core::Vector3Double{0.25, 0.44, 0.86});
    canyonContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    canyonContext.elevationMeters = 880.0;
    canyonContext.worldPositionMeters = makeRadialQueryPosition(canyonContext, 0.0);
    canyonContext.surfaceTemperatureKelvin = 301.0;
    canyonContext.budykoAridityIndex = 8.5;
    canyonContext.localSlopeGradient = 0.72;
    canyonContext.coarseSiliciclasticThicknessMeters = 450.0;
    canyonContext.fineSiliciclasticThicknessMeters = 450.0;
    canyonContext.sedimentLithificationFraction = 0.90;
    canyonContext.crustalTotalThicknessMeters = 32'000.0;
    canyonContext.planetSeed = 42U;
    canyonContext.columnIndex = 19U;

    const RegionalArchetypeWeights canyonWeights = evaluateRegionalArchetype(canyonContext);
    const ArchetypeLandCornerElevationSample cutoffCanyon =
        evaluateArchetypeLandCornerElevationSample(canyonContext.unitDirection, canyonContext, canyonWeights, 1.0, 2.0);
    const ArchetypeLandCornerElevationSample coarseCanyon =
        evaluateArchetypeLandCornerElevationSample(canyonContext.unitDirection, canyonContext, canyonWeights, 1.0, 2.5);
    const bool threeDimensionalSelfGated = cutoffCanyon.threeDimensionalDetailAmplitudeMeters == 0.0f &&
                                           coarseCanyon.threeDimensionalDetailAmplitudeMeters == 0.0f &&
                                           terrainArchetypes::detail::evaluateThreeDimensionalFilterGate(2.0) == 0.0 &&
                                           terrainArchetypes::detail::evaluateThreeDimensionalFilterGate(0.25) == 1.0;

    if (!macroHeightPreservedToHorizon || !threeDimensionalSelfGated) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: filter self-gating failed "
                     "(macroHorizon=%d elevNear=%.1fm elev524km=%.1fm, threeDimensionalGate=%d)\n",
                     macroHeightPreservedToHorizon ? 1 : 0, nearAlpineElevation, horizonAlpineElevation,
                     threeDimensionalSelfGated ? 1 : 0);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
