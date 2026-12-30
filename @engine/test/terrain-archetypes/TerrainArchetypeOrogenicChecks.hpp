#pragma once

#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyOrogenicFoldBeltArchetype(const simulation::planetColumns::PlanetColumns& baseColumns,
                                                          core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;

    // 1. Classification contract: high continental fold belt -> OrogenicFoldBelt, low plains -> Fallback.
    WorldArchetypeContext alpineContext{};
    alpineContext.unitDirection = core::normalizeVector(core::Vector3Double{0.48, 0.72, 0.50});
    alpineContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    alpineContext.elevationMeters = 2'150.0;
    alpineContext.solidSeabedElevationMeters = 2'150.0;
    alpineContext.worldPositionMeters = makeRadialQueryPosition(alpineContext, 0.0);
    alpineContext.crustalTotalThicknessMeters = 46'000.0;
    alpineContext.brittleDamage = 0.42;
    alpineContext.localSlopeGradient = 0.14;
    alpineContext.surfaceTemperatureKelvin = 273.5;
    alpineContext.snowMassKilogramsPerSquareMeter = 180.0;
    alpineContext.felsicFraction = 0.78;
    alpineContext.basaltFraction = 0.14;
    alpineContext.carbonateFraction = 0.08;
    alpineContext.vegetationCarbonKilogramsPerSquareMeter = 0.40;
    alpineContext.planetSeed = 202604U;
    alpineContext.columnIndex = 88U;

    const RegionalArchetypeWeights alpineWeights = evaluateRegionalArchetype(alpineContext);
    WorldArchetypeContext lowlandContext = alpineContext;
    lowlandContext.elevationMeters = 180.0;
    lowlandContext.crustalTotalThicknessMeters = 26'000.0;
    lowlandContext.brittleDamage = 0.02;
    lowlandContext.localSlopeGradient = 0.002;
    const RegionalArchetypeWeights lowlandWeights = evaluateRegionalArchetype(lowlandContext);

    if (alpineWeights.primaryIdentifier != ArchetypeIdentifier::OrogenicFoldBelt || alpineWeights.isFallback ||
        lowlandWeights.primaryIdentifier != ArchetypeIdentifier::Fallback || !lowlandWeights.isFallback) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: OrogenicFoldBelt regional classification failed\n");
        return false;
    }

    // 2. Macro relief span across a 6 km alpine transect: carved deep valleys below base + towering peaks above base,
    //    and bitwise determinism on repeat evaluation.
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(alpineContext.unitDirection, eastTangent, northTangent);
    double minimumReliefMeters = std::numeric_limits<double>::infinity();
    double maximumReliefMeters = -std::numeric_limits<double>::infinity();
    for (int offsetNorth = -3'000; offsetNorth <= 3'000; offsetNorth += 300) {
        for (int offsetEast = -3'000; offsetEast <= 3'000; offsetEast += 300) {
            const core::Vector3Double shiftedDirection = core::normalizeVector(core::addVectors(
                alpineContext.unitDirection,
                core::addVectors(
                    core::scaleVector(eastTangent, static_cast<double>(offsetEast) / alpineContext.planetRadiusMeters),
                    core::scaleVector(northTangent,
                                      static_cast<double>(offsetNorth) / alpineContext.planetRadiusMeters))));
            const core::Vector3Double queryPoint =
                core::scaleVector(shiftedDirection, alpineContext.planetRadiusMeters + alpineContext.elevationMeters);
            const LocalFeatureArchetypeResult firstSample = evaluateLocalFeatureArchetype(
                queryPoint, alpineContext, alpineWeights,
                ArchetypeLodContext{.lodLevel = 4U, .tileEdgeMeters = 256.0, .horizontalFilterWidthMeters = 4.0});
            const LocalFeatureArchetypeResult secondSample = evaluateLocalFeatureArchetype(
                queryPoint, alpineContext, alpineWeights,
                ArchetypeLodContext{.lodLevel = 4U, .tileEdgeMeters = 256.0, .horizontalFilterWidthMeters = 4.0});
            if (firstSample != secondSample) {
                std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: OrogenicFoldBelt evaluation not deterministic\n");
                return false;
            }
            const double reliefDeltaMeters = -firstSample.volume.signedDistanceMeters;
            minimumReliefMeters = std::min(minimumReliefMeters, reliefDeltaMeters);
            maximumReliefMeters = std::max(maximumReliefMeters, reliefDeltaMeters);
        }
    }
    if (!(minimumReliefMeters < -200.0 && maximumReliefMeters > 450.0 &&
          (maximumReliefMeters - minimumReliefMeters) > 800.0)) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: OrogenicFoldBelt relief span too flat [%.1f, %.1f] m\n",
                     minimumReliefMeters, maximumReliefMeters);
        return false;
    }

    // 3. Snow shedding on steep rock faces vs flat cold ledges + mineralogy albedo ordering (carbonate > felsic >
    //    mafic) + zero vegetation on barren pre-biosphere worlds.
    const double highSummitElevationMeters = alpineContext.elevationMeters + 520.0;
    const core::Vector3Double highSummitPosition =
        core::scaleVector(alpineContext.unitDirection, alpineContext.planetRadiusMeters + highSummitElevationMeters);
    const ArchetypeThreeDimensionalDetailSample sheerCliffMatter = evaluateArchetypeThreeDimensionalSurfaceMatter(
        highSummitPosition, highSummitElevationMeters, highSummitElevationMeters, eastTangent, 0.50, alpineContext,
        alpineWeights, 0.5);
    const ArchetypeThreeDimensionalDetailSample snowyLedgeMatter = evaluateArchetypeThreeDimensionalSurfaceMatter(
        highSummitPosition, highSummitElevationMeters, highSummitElevationMeters, alpineContext.unitDirection, 0.94,
        alpineContext, alpineWeights, 0.5);

    WorldArchetypeContext dolomitesContext = alpineContext;
    dolomitesContext.carbonateFraction = 0.92;
    dolomitesContext.felsicFraction = 0.05;
    dolomitesContext.basaltFraction = 0.03;
    WorldArchetypeContext basaltCordilleraContext = alpineContext;
    basaltCordilleraContext.carbonateFraction = 0.02;
    basaltCordilleraContext.felsicFraction = 0.08;
    basaltCordilleraContext.basaltFraction = 0.90;
    const ArchetypeThreeDimensionalDetailSample dolomitesCliff = evaluateArchetypeThreeDimensionalSurfaceMatter(
        highSummitPosition, highSummitElevationMeters, highSummitElevationMeters, eastTangent, 0.48, dolomitesContext,
        alpineWeights, 0.5);
    const ArchetypeThreeDimensionalDetailSample basaltCliff = evaluateArchetypeThreeDimensionalSurfaceMatter(
        highSummitPosition, highSummitElevationMeters, highSummitElevationMeters, eastTangent, 0.48,
        basaltCordilleraContext, alpineWeights, 0.5);

    WorldArchetypeContext barrenContext = alpineContext;
    barrenContext.vegetationCarbonKilogramsPerSquareMeter = 0.0;
    const double warmValleyElevationMeters = alpineContext.elevationMeters - 480.0;
    const core::Vector3Double warmValleyPosition =
        core::scaleVector(alpineContext.unitDirection, alpineContext.planetRadiusMeters + warmValleyElevationMeters);
    const ArchetypeThreeDimensionalDetailSample vegetatedValley = evaluateArchetypeThreeDimensionalSurfaceMatter(
        warmValleyPosition, warmValleyElevationMeters, warmValleyElevationMeters, alpineContext.unitDirection, 0.96,
        alpineContext, alpineWeights, 0.5);
    const ArchetypeThreeDimensionalDetailSample barrenValley = evaluateArchetypeThreeDimensionalSurfaceMatter(
        warmValleyPosition, warmValleyElevationMeters, warmValleyElevationMeters, alpineContext.unitDirection, 0.96,
        barrenContext, alpineWeights, 0.5);

    const bool matterValid = sheerCliffMatter.hasMaterialOverride && snowyLedgeMatter.hasMaterialOverride &&
                             sheerCliffMatter.snowIceCoverFraction < 0.01f &&
                             snowyLedgeMatter.snowIceCoverFraction > 0.85f &&
                             snowyLedgeMatter.linearAlbedoRgb.r > sheerCliffMatter.linearAlbedoRgb.r + 0.35f &&
                             dolomitesCliff.linearAlbedoRgb.r > sheerCliffMatter.linearAlbedoRgb.r &&
                             sheerCliffMatter.linearAlbedoRgb.r > basaltCliff.linearAlbedoRgb.r &&
                             vegetatedValley.linearAlbedoRgb.g > vegetatedValley.linearAlbedoRgb.r &&
                             barrenValley.primaryMatterClass != surfaceExplorer::surfaceMatterClassOrganicTurfMoss;
    if (!matterValid) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: OrogenicFoldBelt snow-shedding or mineralogy check failed "
                     "(cliffSnow=%.2f ledgeSnow=%.2f dolR=%.3f felsR=%.3f basR=%.3f)\n",
                     sheerCliffMatter.snowIceCoverFraction, snowyLedgeMatter.snowIceCoverFraction,
                     dolomitesCliff.linearAlbedoRgb.r, sheerCliffMatter.linearAlbedoRgb.r,
                     basaltCliff.linearAlbedoRgb.r);
        return false;
    }

    // 4. Planet catalog pin selection lands OrogenicFoldBelt pins directly on the highest alpine peaks (1T == NT).
    auto alpineColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(baseColumns);
    alpineColumns->revision = baseColumns.revision + 25U;
    const std::uint32_t totalColumns = alpineColumns->columnCount();
    std::uint32_t expectedPeakColumn = 0U;
    double highestAssignedElevationMeters = -1.0e9;
    for (std::uint32_t columnIndex = 0U; columnIndex < totalColumns; ++columnIndex) {
        const double coordinateY = alpineColumns->grid->cellDirections[columnIndex].coordinateY;
        alpineColumns->surfaceTemperatureKelvin[columnIndex] = 276.0;
        alpineColumns->surfaceLiquidFraction[columnIndex] = 0.0;
        alpineColumns->waterMassKilograms[columnIndex] = 0.0;
        alpineColumns->crustalTotalThicknessMeters[columnIndex] = coordinateY > 0.25 ? 46'000.0 : 28'000.0;
        alpineColumns->brittleDamage[columnIndex] = coordinateY > 0.25 ? 0.45 : 0.03;
        const double assignedElevationMeters = coordinateY > 0.25 ? (1'800.0 + 1'900.0 * coordinateY) : 220.0;
        alpineColumns->elevationMeters[columnIndex] = assignedElevationMeters;
        if (assignedElevationMeters > highestAssignedElevationMeters) {
            highestAssignedElevationMeters = assignedElevationMeters;
            expectedPeakColumn = columnIndex;
        }
    }
    const PlanetArchetypeCatalog catalogSingle =
        buildPlanetArchetypeCatalog(*alpineColumns, LiveArchetypeEvents{}, ArchetypeDebugSettings{}, nullptr);
    const PlanetArchetypeCatalog catalogFour =
        buildPlanetArchetypeCatalog(*alpineColumns, LiveArchetypeEvents{}, ArchetypeDebugSettings{}, &fourThreadQueue);
    const auto& orogenicSummary =
        catalogSingle.summaries[archetypeIdentifierIndex(ArchetypeIdentifier::OrogenicFoldBelt)];
    bool sawPeakPin = false;
    for (const PlanetArchetypePin& pin : catalogSingle.pins) {
        if (pin.identifier == ArchetypeIdentifier::OrogenicFoldBelt && pin.columnIndex == expectedPeakColumn) {
            sawPeakPin = true;
        }
    }
    if (!(catalogSingle == catalogFour && orogenicSummary.columnCount > 0U && orogenicSummary.pinCount >= 1U &&
          sawPeakPin)) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: OrogenicFoldBelt catalog pin selection failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
