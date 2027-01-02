// Cohesive terrain-archetype engine test entry point (258 lines): orchestrates archetype relief, fluid, geological
// stack, sea-level invariance, and planetary relief parity suites on deterministic fixtures.
#include "TerrainArchetypeTests.hpp"

#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "terrain-archetypes/TerrainArchetypeCascadeChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeDirectSamplerChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeEpochChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeErosionAndTransitionChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeForestFloorChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeGlacialChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeImpactFieldChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeLayeredCompositionChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeLodContextChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeOrogenicChecks.hpp"
#include "terrain-archetypes/TerrainArchetypePillarFieldChecks.hpp"
#include "terrain-archetypes/TerrainArchetypePrismaticChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeSeaLevelChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeStratifiedIncisionChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeTerrestrialFluidChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/TerrainArchetypeTileCacheChecks.hpp"
#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <stop_token>
#include <vector>

namespace derivean::engine::test {
namespace {

[[nodiscard]] bool verifyVoxelColumnContextBuilders() {
    using namespace terrainArchetypes;

    const surfaceExplorer::SurfaceVoxelColumn voxelColumn = surfaceExplorer::makeSurfaceVoxelColumn(345.25);
    const core::Vector3Double direction = core::normalizeVector(core::Vector3Double{1.0, 2.0, -1.0});
    LiveArchetypeEvents liveEvents{};
    liveEvents.livePrecipitationRateMetersPerSecond = 1.5e-6;
    const WorldArchetypeContext voxelContext = buildWorldArchetypeContextFromSurfaceVoxelColumn(
        voxelColumn, direction, defaultPlanetRadiusMeters, nullptr, liveEvents);

    surfaceExplorer::SurfaceMaterialSample materialSample{};
    materialSample.column = voxelColumn;
    materialSample.surfaceTemperatureKelvin = 282.0f;
    materialSample.nearestColumnIndex = 19U;
    materialSample.oceanSurfaceDecomposition.hasWater = true;
    materialSample.oceanSurfaceDecomposition.solidBedElevationMeters = -120.0;
    materialSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters = 120.0;
    materialSample.oceanSurfaceDecomposition.seaIceConcentrationFraction = 0.25f;
    const WorldArchetypeContext materialContext =
        buildWorldArchetypeContextFromSurfaceMaterialSample(materialSample, direction, defaultPlanetRadiusMeters);

    const bool valid =
        std::abs(voxelContext.elevationMeters - surfaceExplorer::surfaceVoxelColumnElevationMeters(voxelColumn)) <
            1.0e-6 &&
        std::abs(voxelContext.livePrecipitationRateMetersPerSecond - 1.5e-6) < 1.0e-12 &&
        materialContext.columnIndex == 19U && std::abs(materialContext.elevationMeters - (-120.0)) < 1.0e-6 &&
        std::abs(materialContext.waterDepthMeters - 120.0) < 1.0e-6 &&
        std::abs(materialContext.surfaceIceFraction - 0.25) < 1.0e-6 &&
        detail::verifyShiftedSurfaceMaterialSampleBuilders(materialSample, direction);
    if (!valid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: SurfaceVoxelColumn context builders failed\n");
    }
    return valid;
}

[[nodiscard]] bool verifyPlanetCatalogAndParallelDeterminism() {
    using namespace terrainArchetypes;

    core::WorkQueue fourThreadQueue(4U);
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 3U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 0U;

    const auto snapshot = planetRun::PlanetModel::initialize(configuration, 1U, std::stop_token{}, fourThreadQueue);
    if (!snapshot || !*snapshot || !(*snapshot)->columns() || !(*snapshot)->columns()->grid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: PlanetModel::initialize failed\n");
        return false;
    }

    const auto& stepZeroColumns = *(*snapshot)->columns();
    const std::uint32_t totalColumns = stepZeroColumns.columnCount();

    // 1. Step-0 Hadean planet: classified as MoltenSilicateOcean with 1T == NT catalog equality.
    const PlanetArchetypeCatalog stepZeroSingleThread =
        buildPlanetArchetypeCatalog(stepZeroColumns, LiveArchetypeEvents{}, ArchetypeDebugSettings{}, nullptr);
    const PlanetArchetypeCatalog stepZeroFourThreads =
        buildPlanetArchetypeCatalog(stepZeroColumns, LiveArchetypeEvents{}, ArchetypeDebugSettings{}, &fourThreadQueue);

    const auto& stepZeroMoltenSummary =
        stepZeroSingleThread.summaries[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)];
    const bool stepZeroValid =
        stepZeroSingleThread == stepZeroFourThreads && stepZeroSingleThread.totalColumnCount == totalColumns &&
        stepZeroSingleThread.revision == stepZeroColumns.revision &&
        stepZeroMoltenSummary.columnCount == totalColumns && stepZeroSingleThread.fallbackColumnCount == 0U &&
        stepZeroSingleThread.fallbackCoverageFraction == 0.0 &&
        stepZeroMoltenSummary.pinCount == maximumPinsPerArchetype;
    if (!stepZeroValid) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: Step-0 magma ocean catalog failed (total=%u molten=%u pins=%u)\n",
                     totalColumns, stepZeroMoltenSummary.columnCount, stepZeroMoltenSummary.pinCount);
        return false;
    }

    // 2. Mixed Era-1 planet containing MoltenSilicateOcean, LiquidWaterOcean (with sea ice), and Fallback continents.
    auto mixedColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(stepZeroColumns);
    mixedColumns->revision = stepZeroColumns.revision + 10U;
    const auto& grid = *mixedColumns->grid;
    const double waterDensity = simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    for (std::uint32_t columnIndex = 0U; columnIndex < totalColumns; ++columnIndex) {
        const double coordinateY = grid.cellDirections[columnIndex].coordinateY;
        const double areaSquareMeters = grid.cellAreasSquareMeters[columnIndex];
        mixedColumns->surfaceLiquidFraction[columnIndex] = 0.0;
        mixedColumns->waterMassKilograms[columnIndex] = 0.0;
        mixedColumns->surfaceIceMassKilograms[columnIndex] = 0.0;
        mixedColumns->surfaceIceFraction[columnIndex] = 0.0;
        mixedColumns->lithosphereThicknessMeters[columnIndex] = 25'000.0;

        if (coordinateY > 0.35) {
            // Northern molten silicate belt.
            mixedColumns->surfaceTemperatureKelvin[columnIndex] = 1'850.0;
            mixedColumns->surfaceLiquidFraction[columnIndex] = 0.85;
            mixedColumns->lithosphereThicknessMeters[columnIndex] = 200.0;
            mixedColumns->elevationMeters[columnIndex] = 50.0;
        } else if (coordinateY < -0.35) {
            // Southern liquid water ocean with polar sea ice.
            mixedColumns->surfaceTemperatureKelvin[columnIndex] = coordinateY < -0.75 ? 268.0 : 285.0;
            mixedColumns->waterMassKilograms[columnIndex] = areaSquareMeters * waterDensity * 2'400.0;
            mixedColumns->surfaceIceFraction[columnIndex] = coordinateY < -0.75 ? 0.70 : 0.0;
            mixedColumns->elevationMeters[columnIndex] = -2'400.0;
        } else {
            // Equatorial dry continent (uncovered Era-1 Fallback patch).
            mixedColumns->surfaceTemperatureKelvin[columnIndex] = 294.0;
            mixedColumns->elevationMeters[columnIndex] = 650.0;
        }
    }

    const PlanetArchetypeCatalog mixedSingleThread =
        buildPlanetArchetypeCatalog(*mixedColumns, LiveArchetypeEvents{}, ArchetypeDebugSettings{}, nullptr);
    const PlanetArchetypeCatalog mixedFourThreads =
        buildPlanetArchetypeCatalog(*mixedColumns, LiveArchetypeEvents{}, ArchetypeDebugSettings{}, &fourThreadQueue);

    const auto& fallbackSummary = mixedSingleThread.summaries[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)];
    const auto& moltenSummary =
        mixedSingleThread.summaries[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)];
    const auto& waterSummary =
        mixedSingleThread.summaries[archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean)];
    std::uint32_t summedColumns = 0U;
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        summedColumns += mixedSingleThread.summaries[archetypeIdentifierIndex(identifier)].columnCount;
    }

    bool allPinsValid = !mixedSingleThread.pins.empty();
    bool sawFallbackPin = false;
    for (const PlanetArchetypePin& pin : mixedSingleThread.pins) {
        const double directionLength = core::computeVectorLength(pin.unitDirection);
        if (pin.stableIdentifier.isEmpty() || std::abs(directionLength - 1.0) > 1.0e-6 ||
            !std::isfinite(pin.latitudeDegrees) || !std::isfinite(pin.longitudeDegrees) ||
            pin.isFallback != (pin.identifier == ArchetypeIdentifier::Fallback)) {
            allPinsValid = false;
        }
        sawFallbackPin = sawFallbackPin || pin.isFallback;
    }

    const double expectedFallbackCoverage =
        static_cast<double>(fallbackSummary.columnCount) / static_cast<double>(totalColumns);
    const bool mixedCatalogValid =
        mixedSingleThread == mixedFourThreads && summedColumns == totalColumns && fallbackSummary.columnCount > 0U &&
        moltenSummary.columnCount > 0U && waterSummary.columnCount > 0U && fallbackSummary.pinCount >= 1U &&
        fallbackSummary.pinCount <= maximumPinsPerArchetype && moltenSummary.pinCount >= 1U &&
        moltenSummary.pinCount <= maximumPinsPerArchetype && waterSummary.pinCount >= 1U &&
        waterSummary.pinCount <= maximumPinsPerArchetype &&
        std::abs(mixedSingleThread.fallbackCoverageFraction - expectedFallbackCoverage) < 1.0e-12 && allPinsValid &&
        sawFallbackPin;
    if (!mixedCatalogValid) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: mixed Era-1 planet catalog check failed\n");
        return false;
    }

    // 3. Batch column evaluation 1T == NT bitwise equality across every column of mixedColumns.
    struct ColumnEvaluationSnapshot {
        RegionalArchetypeWeights regionalWeights{};
        ArchetypeLandCornerElevationSample cornerElevation{};
    };

    const auto evaluateColumn = [&](std::size_t columnIndex) noexcept -> ColumnEvaluationSnapshot {
        const WorldArchetypeContext context =
            buildWorldArchetypeContextFromPlanetColumn(*mixedColumns, static_cast<std::uint32_t>(columnIndex));
        const RegionalArchetypeWeights weights = evaluateRegionalArchetype(context);
        const ArchetypeLandCornerElevationSample corner = evaluateArchetypeLandCornerElevationSample(
            context.unitDirection, context, weights, 1.0, canonicalSurfaceBaseElevationFilterWidthMeters);
        return ColumnEvaluationSnapshot{.regionalWeights = weights, .cornerElevation = corner};
    };

    std::vector<ColumnEvaluationSnapshot> batchSingleThread(totalColumns);
    for (std::size_t columnIndex = 0U; columnIndex < totalColumns; ++columnIndex) {
        batchSingleThread[columnIndex] = evaluateColumn(columnIndex);
    }
    std::vector<ColumnEvaluationSnapshot> batchFourThreads(totalColumns);
    fourThreadQueue.runBatch(totalColumns, [&](std::size_t columnIndex) {
        batchFourThreads[columnIndex] = evaluateColumn(columnIndex);
    });
    for (std::size_t columnIndex = 0U; columnIndex < totalColumns; ++columnIndex) {
        const auto& single = batchSingleThread[columnIndex];
        const auto& parallel = batchFourThreads[columnIndex];
        if (single.regionalWeights != parallel.regionalWeights ||
            single.cornerElevation.valid != parallel.cornerElevation.valid ||
            single.cornerElevation.solidBedElevationMeters != parallel.cornerElevation.solidBedElevationMeters ||
            single.cornerElevation.threeDimensionalDetailAmplitudeMeters !=
                parallel.cornerElevation.threeDimensionalDetailAmplitudeMeters) {
            std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: 1T != NT mismatch in batch column evaluation\n");
            return false;
        }
    }

    if (!detail::verifyDirectRawScvtContextSampler(**snapshot) ||
        !detail::verifyOrogenicFoldBeltArchetype(stepZeroColumns, fourThreadQueue) ||
        !detail::verifyStratifiedFluvialIncisionArchetype(stepZeroColumns, fourThreadQueue) ||
        !detail::verifyGlacialCryosphereTroughArchetype(stepZeroColumns, fourThreadQueue) ||
        !detail::verifyJointedArenitePillarFieldArchetype(stepZeroColumns, fourThreadQueue) ||
        !detail::verifyCarbonateCascadeTerraceArchetype(stepZeroColumns, fourThreadQueue) ||
        !detail::verifyHumusCanopyFloorArchetype(stepZeroColumns, fourThreadQueue) ||
        !detail::verifyErodedReliefAndSharpGeologicalTransitions() ||
        !detail::verifyBolideImpactFieldArchetype(stepZeroColumns, fourThreadQueue) ||
        !detail::verifyTerrestrialChannelFluidArchetypes() || !detail::verifyTerrainArchetypeTileCaches(**snapshot) ||
        !detail::verifyTerrainArchetypeLayeredCompositionAndBandBTiming(stepZeroColumns, fourThreadQueue) ||
        !detail::verifySeaLevelTranslationInvarianceAndBoundaries(stepZeroColumns, fourThreadQueue)) {
        return false;
    }

    return true;
}

} // namespace

bool checkTerrainArchetypes() {
    return detail::verifyRawFallbackAndLiveSurficialModifiers() &&
           detail::verifyMoltenOceanWaterOceanBudgetAndToggles() && detail::verifyArchetypeLodContextSelfGating() &&
           detail::verifyPrismaticCoolingAndMegablockRecipeInvariants() && verifyVoxelColumnContextBuilders() &&
           verifyPlanetCatalogAndParallelDeterminism();
}

} // namespace derivean::engine::test
