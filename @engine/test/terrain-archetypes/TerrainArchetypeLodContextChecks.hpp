#pragma once

#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeHierarchy.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateMicroClutterArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::engine::test::detail {

// Verifies physical ArchetypeLodContext self-gating:
// 1. Macro landforms retain full-height macro silhouette out to the 524+ km planetary horizon (never attenuated toward
// 0).
// 2. 3D Dual Contouring overhangs self-gate strictly to 0.0f beyond lodLevel > 2 or horizontalFilterWidthMeters > 2.0
// m.
// 3. Micro-clutter self-gates cleanly to zero instances beyond its physical distance / meters-per-pixel visibility
// cutoff.
[[nodiscard]] inline bool verifyArchetypeLodContextSelfGating() {
    using namespace terrainArchetypes;

    // 1. Orogenic mountain ridge: macro silhouette height persists at 524 km (LOD 14) without collapsing toward zero.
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

    const ArchetypeLodContext nearLodContext{
        .lodLevel = 0U,
        .tileEdgeMeters = 16.0,
        .distanceToObserverMeters = 32.0,
        .horizontalFilterWidthMeters = 0.25,
        .metersPerPixel = 0.03,
    };
    const ArchetypeLodContext horizonLodContext{
        .lodLevel = 14U,
        .tileEdgeMeters = 262'144.0,
        .distanceToObserverMeters = 524'288.0,
        .horizontalFilterWidthMeters = 4'096.0,
        .metersPerPixel = 480.0,
    };

    const RegionalArchetypeWeights alpineWeights = evaluateRegionalArchetype(alpineContext);
    const LocalFeatureArchetypeResult nearAlpine =
        evaluateLocalFeatureArchetype(alpineContext.worldPositionMeters, alpineContext, alpineWeights, nearLodContext);
    const LocalFeatureArchetypeResult horizonAlpine = evaluateLocalFeatureArchetype(
        alpineContext.worldPositionMeters, alpineContext, alpineWeights, horizonLodContext);
    const double nearAlpineElevation = alpineContext.elevationMeters - nearAlpine.volume.signedDistanceMeters;
    const double horizonAlpineElevation = alpineContext.elevationMeters - horizonAlpine.volume.signedDistanceMeters;
    const bool macroHeightPreservedToHorizon =
        alpineWeights.primaryIdentifier == ArchetypeIdentifier::OrogenicFoldBelt && horizonAlpineElevation > 2'000.0 &&
        nearAlpineElevation > 2'000.0 && horizonAlpine.volume.threeDimensionalDetailAmplitudeMeters == 0.0f;

    // 2. Stratified canyon cliff: 3D overhang detail self-gates to 0 at LOD 3 / 2.5 m filter width.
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

    const ArchetypeLodContext farLodLevelContext{
        .lodLevel = 3U,
        .tileEdgeMeters = 128.0,
        .distanceToObserverMeters = 540.0,
        .horizontalFilterWidthMeters = 2.0,
        .metersPerPixel = 0.65,
    };
    const ArchetypeLodContext coarseFilterContext{
        .lodLevel = 2U,
        .tileEdgeMeters = 160.0,
        .distanceToObserverMeters = 240.0,
        .horizontalFilterWidthMeters = 2.5,
        .metersPerPixel = 0.30,
    };
    const RegionalArchetypeWeights canyonWeights = evaluateRegionalArchetype(canyonContext);
    const LocalFeatureArchetypeResult farCanyon = evaluateLocalFeatureArchetype(
        canyonContext.worldPositionMeters, canyonContext, canyonWeights, farLodLevelContext);
    const LocalFeatureArchetypeResult coarseCanyon = evaluateLocalFeatureArchetype(
        canyonContext.worldPositionMeters, canyonContext, canyonWeights, coarseFilterContext);
    const bool threeDimensionalSelfGated = farCanyon.volume.threeDimensionalDetailAmplitudeMeters == 0.0f &&
                                           coarseCanyon.volume.threeDimensionalDetailAmplitudeMeters == 0.0f;

    // 3. Micro-clutter self-gating: emits near the observer and emits strictly zero instances past 160 m or 0.16 m/px.
    WorldArchetypeContext moltenContext{};
    moltenContext.unitDirection = core::normalizeVector(core::Vector3Double{0.6, 0.8, 0.0});
    moltenContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    moltenContext.elevationMeters = 100.0;
    moltenContext.worldPositionMeters = makeRadialQueryPosition(moltenContext, 0.0);
    moltenContext.surfaceTemperatureKelvin = 1'650.0;
    moltenContext.surfaceLiquidFraction = 0.72;
    moltenContext.crustalTotalThicknessMeters = 2'000.0;
    moltenContext.planetSeed = 1337U;
    moltenContext.columnIndex = 12U;

    const ArchetypeCompositeSample nearClutter = evaluateArchetypeHierarchy(
        moltenContext.worldPositionMeters, moltenContext, LiveArchetypeEvents{}, nearLodContext);
    const ArchetypeCompositeSample farDistanceClutter =
        evaluateArchetypeHierarchy(moltenContext.worldPositionMeters, moltenContext, LiveArchetypeEvents{},
                                   ArchetypeLodContext{.lodLevel = 1U,
                                                       .tileEdgeMeters = 32.0,
                                                       .distanceToObserverMeters = 220.0,
                                                       .horizontalFilterWidthMeters = 0.50,
                                                       .metersPerPixel = 0.05});
    const ArchetypeCompositeSample coarsePixelClutter =
        evaluateArchetypeHierarchy(moltenContext.worldPositionMeters, moltenContext, LiveArchetypeEvents{},
                                   ArchetypeLodContext{.lodLevel = 0U,
                                                       .tileEdgeMeters = 16.0,
                                                       .distanceToObserverMeters = 40.0,
                                                       .horizontalFilterWidthMeters = 0.25,
                                                       .metersPerPixel = 0.25});
    const bool clutterSelfGated =
        !nearClutter.instances.empty() && farDistanceClutter.instances.empty() && coarsePixelClutter.instances.empty();

    if (!macroHeightPreservedToHorizon || !threeDimensionalSelfGated || !clutterSelfGated) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: ArchetypeLodContext self-gating failed "
                     "(macroHorizon=%d elevNear=%.1fm elev524km=%.1fm, threeDimensionalGate=%d, clutterGate=%d)\n",
                     macroHeightPreservedToHorizon ? 1 : 0, nearAlpineElevation, horizonAlpineElevation,
                     threeDimensionalSelfGated ? 1 : 0, clutterSelfGated ? 1 : 0);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
