#pragma once

#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeHierarchy.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyDirectRawScvtContextSampler(const planetRun::Snapshot& stepZeroSnapshot) {
    using namespace terrainArchetypes;

    // 1. Step-0 Hadean magma ocean sampled directly via sampleWorldArchetypeContextDirect.
    const auto stepZeroReliefData =
        surfaceExplorer::buildAuthoritativeCrustalReliefData(stepZeroSnapshot, nullptr, true, true);
    surfaceExplorer::SurfaceRelief stepZeroRelief{};
    stepZeroRelief.planetaryCells = std::make_shared<const surfaceExplorer::PlanetarySurfaceRelief>(stepZeroReliefData.relief);
    stepZeroRelief.sourceMatterRevision = stepZeroReliefData.relief.sourceMatterRevision;

    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const core::Vector3Double queryDirection = core::normalizeVector(core::Vector3Double{0.3, 0.9, 0.31});
    const double radiusMeters = stepZeroReliefData.relief.referenceRadiusMeters;
    const WorldArchetypeContext moltenDirect = sampleWorldArchetypeContextDirect(
        stepZeroRelief, queryDirection, radiusMeters, triangleHint);
    const ArchetypeCompositeSample moltenSample =
        evaluateArchetypeHierarchy(moltenDirect.worldPositionMeters, moltenDirect);

    if (moltenSample.regionalWeights.primaryIdentifier != ArchetypeIdentifier::MoltenSilicateOcean ||
        !moltenSample.fluid.hasFluid || moltenDirect.surfaceTemperatureKelvin < 1'200.0 ||
        moltenDirect.planetSeed != stepZeroSnapshot.planetSeed) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: direct Step-0 magma ocean sample failed\n");
        return false;
    }

    // 2. Fallback dry land MUST equal pure linear SCVT interpolation (zero hidden v5 procedural relief!) and
    //    LiquidWaterOcean MUST carry raw JONSWAP wave fields + Archimedes sea-ice freeboard directly.
    auto customPlanetary = std::make_shared<surfaceExplorer::PlanetarySurfaceRelief>(stepZeroReliefData.relief);
    const auto& grid = *customPlanetary->grid;
    const std::size_t cellCount = grid.totalCellCount;
    customPlanetary->hasAuthoritativeMoltenSurface = false;
    customPlanetary->hasAuthoritativeSurfaceWater = true;
    customPlanetary->hasAuthoritativeSeaIce = true;
    customPlanetary->hasSolidifiedBasaltCrust = false;
    customPlanetary->hasImpactCraters = false;
    customPlanetary->processFields.sourceColumns.reset();
    customPlanetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 0.0f);
    customPlanetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    customPlanetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.0f);
    customPlanetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 0.0f);
    customPlanetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount, 0.0f);
    customPlanetary->hydrosphere.cellOceanPeakWavePeriodSeconds.assign(cellCount, 0.0f);
    customPlanetary->hydrosphere.cellOceanWindDirectionX.assign(cellCount, 1.0f);
    customPlanetary->hydrosphere.cellOceanWindDirectionY.assign(cellCount, 0.0f);
    customPlanetary->hydrosphere.cellOceanWindDirectionZ.assign(cellCount, 0.0f);

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        customPlanetary->cellLiquidMassFractions[cellIndex] = 0.0f;
        if (grid.cellDirections[cellIndex].coordinateY >= 0.0) {
            customPlanetary->cellElevationsMeters[cellIndex] = 420.0 + 100.0 * grid.cellDirections[cellIndex].coordinateX;
            customPlanetary->cellSurfaceTemperaturesKelvin[cellIndex] = 290.0f;
            customPlanetary->hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] =
                customPlanetary->cellElevationsMeters[cellIndex];
        } else {
            customPlanetary->cellElevationsMeters[cellIndex] = -1'200.0;
            customPlanetary->cellSurfaceTemperaturesKelvin[cellIndex] = 268.0f;
            customPlanetary->hydrosphere.cellWaterDepthMeters[cellIndex] = 1'200.0f;
            customPlanetary->hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] = 0.0;
            customPlanetary->hydrosphere.cellSurfaceIceFraction[cellIndex] = 0.80f;
            customPlanetary->hydrosphere.cellSeaIceThicknessMeters[cellIndex] = 1.60f;
            customPlanetary->hydrosphere.cellOceanSignificantWaveHeightMeters[cellIndex] = 2.4f;
            customPlanetary->hydrosphere.cellOceanPeakWavePeriodSeconds[cellIndex] = 9.5f;
        }
    }

    surfaceExplorer::SurfaceRelief customRelief{};
    customRelief.planetaryCells = customPlanetary;

    const core::Vector3Double dryDirection = core::normalizeVector(core::Vector3Double{0.25, 0.92, 0.30});
    std::uint32_t expectedHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto locatedDry = world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, dryDirection, expectedHint);
    const double expectedLinearDryElevationMeters =
        locatedDry.barycentricWeights[0U] * customPlanetary->cellElevationsMeters[locatedDry.vertexCellIndices[0U]] +
        locatedDry.barycentricWeights[1U] * customPlanetary->cellElevationsMeters[locatedDry.vertexCellIndices[1U]] +
        locatedDry.barycentricWeights[2U] * customPlanetary->cellElevationsMeters[locatedDry.vertexCellIndices[2U]];

    std::uint32_t dryHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const WorldArchetypeContext dryDirect =
        sampleWorldArchetypeContextDirect(customRelief, dryDirection, radiusMeters, dryHint);
    const ArchetypeCompositeSample dryArchetype =
        evaluateArchetypeHierarchy(dryDirect.worldPositionMeters, dryDirect);

    double sampleSurfaceReliefElevationMeters = 0.0;
    std::uint32_t surfaceReliefHint = surfaceExplorer::invalidDelaunayTriangleHint;
    static_cast<void>(surfaceExplorer::sampleSurfaceReliefWithHint(
        customRelief, glm::dvec3{dryDirection.coordinateX, dryDirection.coordinateY, dryDirection.coordinateZ},
        surfaceReliefHint, &sampleSurfaceReliefElevationMeters));

    const core::Vector3Double oceanDirection = core::normalizeVector(core::Vector3Double{0.1, -0.98, 0.15});
    std::uint32_t oceanHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const WorldArchetypeContext oceanDirect =
        sampleWorldArchetypeContextDirect(customRelief, oceanDirection, radiusMeters, oceanHint);
    const ArchetypeCompositeSample oceanArchetype =
        evaluateArchetypeHierarchy(oceanDirect.worldPositionMeters, oceanDirect);

    const bool dryValid =
        !dryDirect.hasWater && dryArchetype.regionalWeights.primaryIdentifier == ArchetypeIdentifier::Fallback &&
        dryArchetype.volume.linearAlbedoRgb == fallbackLinearAlbedoRgb &&
        std::abs(dryDirect.elevationMeters - expectedLinearDryElevationMeters) < 1.0e-9 &&
        std::abs(sampleSurfaceReliefElevationMeters - expectedLinearDryElevationMeters) < 1.0e-9;

    const bool oceanValid =
        oceanDirect.hasWater &&
        oceanArchetype.regionalWeights.primaryIdentifier == ArchetypeIdentifier::LiquidWaterOcean &&
        std::abs(oceanDirect.solidSeabedElevationMeters - (-1'200.0)) < 1.0e-6 &&
        std::abs(oceanDirect.waterDepthMeters - 1'200.0) < 1.0e-6 &&
        std::abs(oceanDirect.oceanSignificantWaveHeightMeters - 2.4f) < 1.0e-4f &&
        std::abs(oceanDirect.oceanPeakWavePeriodSeconds - 9.5f) < 1.0e-4f &&
        oceanDirect.seaIceFreeboardDeltaMeters > 0.05 && oceanDirect.surfaceIceFraction > 0.75;

    if (!dryValid || !oceanValid) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: direct raw SCVT sampler parity failed "
                     "(dryDiff=%.6f reliefDiff=%.6f oceanWave=%.2f freeboard=%.3f)\n",
                     dryDirect.elevationMeters - expectedLinearDryElevationMeters,
                     sampleSurfaceReliefElevationMeters - expectedLinearDryElevationMeters,
                     oceanDirect.oceanSignificantWaveHeightMeters, oceanDirect.seaIceFreeboardDeltaMeters);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
