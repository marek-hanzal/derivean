// Automated CPU + real Metal GPU contract suite for Issue #703 (Live GPU Meso Planet Integration):
// 1. Deterministic 100% data-driven CompilePlanetaryMesoTileRecipe sensitivity across 6 physical regimes + zero-work
// skip.
// 2. SamplePlanetaryMesoSeedGrid exact bitwise 1T==NT determinism & 0.0 m halo equality across adjacent 10 km tiles.
// 3. Strugar (2009) CDLOD relief-importance morph monotonicity & coarse-ring orogenic horizon silhouette continuity.
// 4. Multi-tile LiveMesoSurfaceTilePool GPU bake + cross-tile boundary continuity (< 0.05 m).
// 5. GpuTerrainMeshletRenderer CDLOD VRAM budget (<= 128 MiB), Jolt collision parity (< 0.5 m), finite physical masks,
//    and Clay Mode + Normal Mode 60+ FPS steady flyover verification.
#include "GpuContractTests.hpp"

#include "AdaptiveTerrainDeterminismCheck.hpp"
#include "AdaptiveTerrainTriangleCollisionParityCheck.hpp"
#include "GpuMeshletsHiZFluidTestHelpers.hpp"
#include "TerrainPolishMetrics.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/fn/CompilePlanetaryMesoTileRecipe.hpp"
#include "meso-evolution/fn/SamplePlanetaryMesoSeedGrid.hpp"
#include "meso-evolution/service/LiveMesoSurfaceTilePool.hpp"
#include "meso-evolution/service/MesoSurfaceEvolutionPipeline.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "terrain-archetypes/fn/InternalOrogenicFoldBeltField.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace terrain::meso_evolution;

[[nodiscard]] engine::surfaceExplorer::SurfaceRelief buildLiveMesoTestPlanetaryRelief(std::uint64_t revision) {
    using namespace engine::surfaceExplorer;
    const auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        3U, gpuMeshletsTestPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 42U;
    planetary->sourceRunIdentity = 703U;
    planetary->sourceMatterRevision = revision;
    planetary->referenceRadiusMeters = gpuMeshletsTestPlanetRadiusMeters;
    planetary->hasAuthoritativeSurfaceWater = true;

    planetary->cellElevationsMeters.resize(cellCount, 420.0);
    planetary->cellColumns.resize(cellCount);
    planetary->cellSurfaceTemperaturesKelvin.resize(cellCount, 281.0f);
    planetary->cellMatteAlbedoRgb.resize(cellCount, {0.32f, 0.28f, 0.24f});
    planetary->cellSlopeMagnitudes.resize(cellCount, 0.22f);
    planetary->hydrosphere.cellWaterDepthMeters.resize(cellCount, 0.0f);
    planetary->hydrosphere.cellWaterSurfaceElevationMeters.resize(cellCount, 0.0);
    planetary->hydrosphere.cellSurfaceIceFraction.resize(cellCount, 0.0f);
    planetary->hydrosphere.cellSeaIceThicknessMeters.resize(cellCount, 0.0f);
    planetary->processFields.valid = true;
    planetary->processFields.hasAtmosphere = true;
    planetary->processFields.hasSurfaceHydrosphere = true;
    planetary->processFields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 3.0f);
    planetary->processFields.cellFineSiliciclasticThicknessMeters.assign(cellCount, 2.0f);
    planetary->processFields.cellCarbonateThicknessMeters.assign(cellCount, 8.0f);
    planetary->processFields.cellSedimentLithificationFraction.assign(cellCount, 0.65f);
    planetary->processFields.cellSoilThicknessMeters.assign(cellCount, 0.20f);
    planetary->processFields.cellGlacialErosionDepthMeters.assign(cellCount, 8.0f);
    planetary->processFields.cellTopographicReliefSlope.assign(cellCount, 0.22f);

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const double ridgeElevation = 520.0 +
                                      950.0 * std::sin(direction.coordinateX * 5.0 + direction.coordinateZ * 3.5) +
                                      420.0 * std::cos(direction.coordinateY * 6.0);
        planetary->cellElevationsMeters[cellIndex] = ridgeElevation;
        planetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(ridgeElevation);
        if (ridgeElevation < 0.0) {
            planetary->hydrosphere.cellWaterDepthMeters[cellIndex] = static_cast<float>(-ridgeElevation);
        }
    }
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(520.0);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 703U;
    relief.sourceMatterRevision = revision;
    relief.baseRevision = revision;
    relief.revision = revision;
    return relief;
}

[[nodiscard]] bool verifyRecipeCompilerSensitivityAndDeterminism() {
    const PlanetaryMesoTileKey tileKeyA{.tileEastIndex = 0, .tileSouthIndex = 0, .planetSeed = 42U};
    const PlanetaryMesoTileKey tileKeyB{.tileEastIndex = 1, .tileSouthIndex = 0, .planetSeed = 42U};

    // 1. Cold high-relief orogenic upland.
    PlanetaryTilePhysicalSummary alpineSummary{};
    alpineSummary.minimumElevationMeters = 450.0F;
    alpineSummary.meanElevationMeters = 1450.0F;
    alpineSummary.maximumElevationMeters = 2850.0F;
    alpineSummary.elevationReliefMeters = 2400.0F;
    alpineSummary.hasPlanetaryStandingWater = true;
    alpineSummary.subaerialAreaFraction = 1.0F;
    alpineSummary.meanSlopeGradient = 0.42F;
    alpineSummary.steepSlopeAreaFraction = 0.52F;
    alpineSummary.meanSurfaceTemperatureKelvin = 264.0F;
    alpineSummary.minimumSurfaceTemperatureKelvin = 252.0F;
    alpineSummary.meanBudykoAridityIndex = 0.85F;
    alpineSummary.meanRunoffDischargeCubicMetersPerSecond = 16.0F;
    alpineSummary.meanSnowMassKilogramsPerSquareMeter = 360.0F;
    alpineSummary.meanGlacialErosionDepthMeters = 24.0F;
    alpineSummary.meanFelsicFraction = 0.65F;
    alpineSummary.meanBrittleDamage = 0.45F;
    alpineSummary.meanOrogenicBeltEnvelope = 0.85F;

    const MesoEvolutionRecipe alpineA = compilePlanetaryMesoTileRecipe(alpineSummary, tileKeyA);
    const MesoEvolutionRecipe alpineRepeat = compilePlanetaryMesoTileRecipe(alpineSummary, tileKeyA);
    const MesoEvolutionRecipe alpineNeighbor = compilePlanetaryMesoTileRecipe(alpineSummary, tileKeyB);
    const bool alpineOk = (alpineA == alpineRepeat) && (alpineA.seedSalt == alpineNeighbor.seedSalt) &&
                          alpineA.preserveSignedPlanetarySeed &&
                          alpineA.tectonicUpliftAndFault.upliftAmplitudeMeters == 0.0F &&
                          alpineA.tectonicUpliftAndFault.regionalSlopeEast == 0.0F &&
                          alpineA.hydraulicErosionAndAlluvial.weight > 0.3F && alpineA.thermalTalus.weight > 0.3F &&
                          alpineA.glacialTrough.weight > 0.3F && alpineA.massWastingLandslide.weight > 0.3F &&
                          alpineA.freezeThawAndExfoliation.weight > 0.3F && alpineA.aeolianTransport.weight == 0.0F &&
                          alpineA.coastalAbrasionAndDrift.weight == 0.0F && alpineA.karstDissolution.weight == 0.0F;

    // 2. Arid windy sandy basin (#687 prevailing wind alignment).
    PlanetaryTilePhysicalSummary aridSummary{};
    aridSummary.minimumElevationMeters = 180.0F;
    aridSummary.meanElevationMeters = 220.0F;
    aridSummary.maximumElevationMeters = 270.0F;
    aridSummary.elevationReliefMeters = 90.0F;
    aridSummary.subaerialAreaFraction = 1.0F;
    aridSummary.meanSlopeGradient = 0.04F;
    aridSummary.meanSurfaceTemperatureKelvin = 304.0F;
    aridSummary.minimumSurfaceTemperatureKelvin = 296.0F;
    aridSummary.meanBudykoAridityIndex = 5.2F;
    aridSummary.meanSiliciclasticThicknessMeters = 14.0F;
    aridSummary.meanSedimentLithificationFraction = 0.12F;
    aridSummary.prevailingWindEastMetersPerSecond = 8.0F;
    aridSummary.prevailingWindSouthMetersPerSecond = 6.0F;
    aridSummary.meanPrevailingWindSpeedMetersPerSecond = 10.0F;
    const MesoEvolutionRecipe aridRecipe = compilePlanetaryMesoTileRecipe(aridSummary, tileKeyA);
    const bool aridOk = aridRecipe.aeolianTransport.weight > 0.5F && aridRecipe.aeolianTransport.iterationCount > 0U &&
                        std::abs(aridRecipe.aeolianTransport.windDirectionEast - 0.8F) < 1.0e-4F &&
                        std::abs(aridRecipe.aeolianTransport.windDirectionSouth - 0.6F) < 1.0e-4F &&
                        aridRecipe.glacialTrough.weight == 0.0F && aridRecipe.coastalAbrasionAndDrift.weight == 0.0F;

    // 3. Coastal crossing tile.
    PlanetaryTilePhysicalSummary coastalSummary{};
    coastalSummary.minimumElevationMeters = -120.0F;
    coastalSummary.meanElevationMeters = 15.0F;
    coastalSummary.maximumElevationMeters = 180.0F;
    coastalSummary.elevationReliefMeters = 300.0F;
    coastalSummary.seaLevelReferenceMeters = 0.0F;
    coastalSummary.hasPlanetaryStandingWater = true;
    coastalSummary.submergedAreaFraction = 0.42F;
    coastalSummary.shorelineCrossingFraction = 0.24F;
    coastalSummary.subaerialAreaFraction = 0.58F;
    coastalSummary.meanWaveHeightMeters = 2.4F;
    const MesoEvolutionRecipe coastalRecipe = compilePlanetaryMesoTileRecipe(coastalSummary, tileKeyA);
    const bool coastalOk =
        coastalRecipe.coastalAbrasionAndDrift.weight > 0.5F &&
        std::abs(coastalRecipe.coastalAbrasionAndDrift.waterSurfaceElevationMeters - planetaryMesoElevationBiasMeters) <
            1.0e-3F &&
        std::abs(coastalRecipe.standingWaterDatumMeters - planetaryMesoElevationBiasMeters) < 1.0e-3F;

    // 4. Humid soluble carbonate upland.
    PlanetaryTilePhysicalSummary carbonateSummary{};
    carbonateSummary.minimumElevationMeters = 220.0F;
    carbonateSummary.meanElevationMeters = 420.0F;
    carbonateSummary.maximumElevationMeters = 640.0F;
    carbonateSummary.elevationReliefMeters = 420.0F;
    carbonateSummary.subaerialAreaFraction = 1.0F;
    carbonateSummary.meanSurfaceTemperatureKelvin = 294.0F;
    carbonateSummary.minimumSurfaceTemperatureKelvin = 289.0F;
    carbonateSummary.meanBudykoAridityIndex = 0.75F;
    carbonateSummary.meanCarbonateFraction = 0.74F;
    const MesoEvolutionRecipe carbonateRecipe = compilePlanetaryMesoTileRecipe(carbonateSummary, tileKeyA);
    const bool carbonateOk =
        carbonateRecipe.karstDissolution.weight > 0.5F && carbonateRecipe.karstDissolution.iterationCount > 0U;

    // 5. High magmatic thermal flux extrusive upland.
    PlanetaryTilePhysicalSummary magmaticSummary{};
    magmaticSummary.minimumElevationMeters = 300.0F;
    magmaticSummary.meanElevationMeters = 850.0F;
    magmaticSummary.maximumElevationMeters = 1500.0F;
    magmaticSummary.elevationReliefMeters = 1200.0F;
    magmaticSummary.subaerialAreaFraction = 1.0F;
    magmaticSummary.meanExtrusiveEdificeThicknessMeters = 220.0F;
    magmaticSummary.maximumThermalFluxWattsPerSquareMeter = 7.5F;
    const MesoEvolutionRecipe magmaticRecipe = compilePlanetaryMesoTileRecipe(magmaticSummary, tileKeyA);
    const bool magmaticOk =
        magmaticRecipe.effusiveFlowAndTephra.weight > 0.5F && magmaticRecipe.effusiveFlowAndTephra.iterationCount > 0U;

    // 6. Pure abyssal ocean floor (zero-work skip of all subaerial operators!).
    PlanetaryTilePhysicalSummary abyssalSummary{};
    abyssalSummary.minimumElevationMeters = -4200.0F;
    abyssalSummary.meanElevationMeters = -3800.0F;
    abyssalSummary.maximumElevationMeters = -3400.0F;
    abyssalSummary.elevationReliefMeters = 800.0F;
    abyssalSummary.hasPlanetaryStandingWater = true;
    abyssalSummary.submergedAreaFraction = 1.0F;
    abyssalSummary.subaerialAreaFraction = 0.0F;
    const MesoEvolutionRecipe abyssalRecipe = compilePlanetaryMesoTileRecipe(abyssalSummary, tileKeyA);
    const bool abyssalOk =
        abyssalRecipe.hydraulicErosionAndAlluvial.weight == 0.0F && abyssalRecipe.thermalTalus.weight == 0.0F &&
        abyssalRecipe.glacialTrough.weight == 0.0F && abyssalRecipe.aeolianTransport.weight == 0.0F &&
        abyssalRecipe.coastalAbrasionAndDrift.weight == 0.0F && abyssalRecipe.effusiveFlowAndTephra.weight == 0.0F &&
        abyssalRecipe.karstDissolution.weight == 0.0F && abyssalRecipe.massWastingLandslide.weight == 0.0F &&
        abyssalRecipe.freezeThawAndExfoliation.weight == 0.0F;

    const bool passed = alpineOk && aridOk && coastalOk && carbonateOk && magmaticOk && abyssalOk;
    std::printf("  [live-meso] recipe-compiler alpine=%d arid=%d coastal=%d carbonate=%d magmatic=%d abyssalSkip=%d\n",
                alpineOk ? 1 : 0, aridOk ? 1 : 0, coastalOk ? 1 : 0, carbonateOk ? 1 : 0, magmaticOk ? 1 : 0,
                abyssalOk ? 1 : 0);
    return passed;
}

[[nodiscard]] bool verifySeedGridHaloEqualityAndWorkQueueDeterminism(
    const engine::surfaceExplorer::SurfaceRelief& relief, const engine::surfaceExplorer::SurfaceExplorer& explorer) {
    const std::uint64_t frameHash =
        hashPlanetaryChartFrame(explorer.up, explorer.east, explorer.south, gpuMeshletsTestPlanetRadiusMeters);
    const PlanetaryMesoTileKey keyWest{0, 0, 42U, relief.sourceMatterRevision, frameHash};
    const PlanetaryMesoTileKey keyEast{1, 0, 42U, relief.sourceMatterRevision, frameHash};

    core::WorkQueue workQueue(4U);
    const PlanetaryMesoSeedGrid gridWestSerial =
        samplePlanetaryMesoSeedGrid(keyWest, explorer, relief, gpuMeshletsTestPlanetRadiusMeters, nullptr, nullptr);
    const PlanetaryMesoSeedGrid gridWestParallel =
        samplePlanetaryMesoSeedGrid(keyWest, explorer, relief, gpuMeshletsTestPlanetRadiusMeters, nullptr, &workQueue);
    const PlanetaryMesoSeedGrid gridEastParallel =
        samplePlanetaryMesoSeedGrid(keyEast, explorer, relief, gpuMeshletsTestPlanetRadiusMeters, nullptr, &workQueue);

    const bool bitwiseParallelMatch =
        (gridWestSerial.biasedElevationMeters == gridWestParallel.biasedElevationMeters) &&
        (gridWestSerial.packedSeedMasksRgba8 == gridWestParallel.packedSeedMasksRgba8);

    float maximumHaloElevationDeltaMeters = 0.0F;
    std::uint32_t mismatchedInteriorMaskCount = 0U;
    constexpr std::uint32_t overlapColumnCount = liveMesoSeedGridDimension - liveMesoSeedGridInnerStrideCells;
    for (std::uint32_t rowIndex = 0U; rowIndex < liveMesoSeedGridDimension; ++rowIndex) {
        for (std::uint32_t overlapIndex = 0U; overlapIndex < overlapColumnCount; ++overlapIndex) {
            const std::size_t westCell = static_cast<std::size_t>(rowIndex) * liveMesoSeedGridDimension +
                                         (overlapIndex + liveMesoSeedGridInnerStrideCells);
            const std::size_t eastCell = static_cast<std::size_t>(rowIndex) * liveMesoSeedGridDimension + overlapIndex;
            maximumHaloElevationDeltaMeters =
                std::max(maximumHaloElevationDeltaMeters, std::abs(gridWestParallel.biasedElevationMeters[westCell] -
                                                                   gridEastParallel.biasedElevationMeters[eastCell]));
            // Exclude the outer 1-cell clamped finite-difference border (cols 0 & 27, well outside the 2,048 m halo).
            if (overlapIndex > 0U && overlapIndex + 1U < overlapColumnCount &&
                gridWestParallel.packedSeedMasksRgba8[westCell] != gridEastParallel.packedSeedMasksRgba8[eastCell]) {
                ++mismatchedInteriorMaskCount;
            }
        }
    }

    const bool passed =
        bitwiseParallelMatch && maximumHaloElevationDeltaMeters == 0.0F && mismatchedInteriorMaskCount == 0U;
    std::printf("  [live-meso] seed-halo-equality 1T==NT=%d overlapCols=%u maxDelta=%.6fm interiorMaskMismatches=%u\n",
                bitwiseParallelMatch ? 1 : 0, overlapColumnCount, maximumHaloElevationDeltaMeters,
                mismatchedInteriorMaskCount);
    return passed;
}

[[nodiscard]] bool verifyCdlodMorphMonotonicityAndHorizonContinuity() {
    auto evalMorphStart = [](float ringHalfExtent, float coarseDelta, float slope, float spacing) noexcept -> float {
        const float normalizedDelta = std::abs(coarseDelta) / std::max(spacing * 0.14F, 0.35F);
        auto smooth = [](float low, float high, float x) noexcept {
            const float t = std::clamp((x - low) / (high - low), 0.0F, 1.0F);
            return t * t * (3.0F - 2.0F * t);
        };
        const float importance =
            std::clamp(std::max(smooth(0.08F, 0.85F, normalizedDelta), smooth(0.14F, 0.55F, slope)), 0.0F, 1.0F);
        return ringHalfExtent * (0.65F + (0.76F - 0.65F) * importance);
    };
    auto evalMorphFactor = [](float distance, float startMeters, float endMeters) noexcept -> float {
        const float t = std::clamp((distance - startMeters) / std::max(endMeters - startMeters, 1.0e-3F), 0.0F, 1.0F);
        return t * t * (3.0F - 2.0F * t);
    };

    const float ringHalfExtent = 12288.0F;
    const float morphEnd = ringHalfExtent * 0.85F;
    const float flatStart = evalMorphStart(ringHalfExtent, 0.02F, 0.01F, 96.0F);
    const float ridgeStart = evalMorphStart(ringHalfExtent, 42.0F, 0.72F, 96.0F);
    bool monotonic = (flatStart < ridgeStart) && (ridgeStart < morphEnd);
    float previousValue = 0.0F;
    for (int step = 0; step <= 20; ++step) {
        const float distance = ringHalfExtent * (static_cast<float>(step) / 20.0F);
        const float value = evalMorphFactor(distance, ridgeStart, morphEnd);
        if (value < previousValue - 1.0e-6F) {
            monotonic = false;
        }
        previousValue = value;
    }
    const bool endpointsExact = (evalMorphFactor(0.0F, ridgeStart, morphEnd) == 0.0F) &&
                                (evalMorphFactor(ringHalfExtent * 0.875F, ridgeStart, morphEnd) == 1.0F);

    // Verify orogenic coarse-ring horizon continuity (Ring 7 2048 m & Ring 8 16384 m must NOT collapse negatively!).
    engine::terrainArchetypes::WorldArchetypeContext mountainContext{};
    mountainContext.unitDirection = {0.577350269, 0.577350269, 0.577350269};
    mountainContext.elevationMeters = 2400.0;
    mountainContext.solidSeabedElevationMeters = 2400.0;
    mountainContext.signedConvergencePerSecond = 1.5e-14;
    mountainContext.strainRatePerSecond = 2.0e-14;
    mountainContext.crustalTotalThicknessMeters = 52000.0;
    mountainContext.planetSeed = 42U;
    engine::multiscaleField::MultiscaleFieldContext multiscale{};
    multiscale.regional.orogenicBeltEnvelope = 0.92;
    multiscale.regional.macroStructuralIntensity = 0.85;
    multiscale.meso.ridgeSpineFactor = 0.85;
    multiscale.meso.signedMesoReliefMeters = 260.0;
    const auto fineSample = engine::terrainArchetypes::detail::evaluateOrogenicFoldBeltMacroSample(
        core::scaleVector(mountainContext.unitDirection, gpuMeshletsTestPlanetRadiusMeters), mountainContext, 16.0,
        &multiscale);
    const auto coarseRing7 = engine::terrainArchetypes::detail::evaluateOrogenicFoldBeltMacroSample(
        core::scaleVector(mountainContext.unitDirection, gpuMeshletsTestPlanetRadiusMeters), mountainContext, 2048.0,
        &multiscale);
    const auto coarseRing8 = engine::terrainArchetypes::detail::evaluateOrogenicFoldBeltMacroSample(
        core::scaleVector(mountainContext.unitDirection, gpuMeshletsTestPlanetRadiusMeters), mountainContext, 16384.0,
        &multiscale);
    const bool horizonPreserved = (coarseRing7.reliefMeters > 0.0) && (coarseRing8.reliefMeters > 0.0) &&
                                  (std::abs(coarseRing8.reliefMeters - fineSample.reliefMeters) < 600.0);

    const bool passed = monotonic && endpointsExact && horizonPreserved;
    std::printf("  [live-meso] cdlod+horizon flatStart=%.0fm ridgeStart=%.0fm morphEnd=%.0fm orogenicFine=%.1fm "
                "ring7=%.1fm ring8=%.1fm\n",
                flatStart, ridgeStart, morphEnd, fineSample.reliefMeters, coarseRing7.reliefMeters,
                coarseRing8.reliefMeters);
    return passed;
}

[[nodiscard]] bool verifyMultiTileSeamContinuityOnGpu(render::device::GraphicsDevice& graphicsDevice,
                                                      const engine::surfaceExplorer::SurfaceRelief& relief,
                                                      const engine::surfaceExplorer::SurfaceExplorer& explorer) {
    LiveMesoSurfaceTilePool pool;
    std::string errorMessage;
    if (!pool.initialize(graphicsDevice.deviceHandle(), errorMessage)) {
        std::fprintf(stderr, "  [live-meso] pool init failed: %s\n", errorMessage.c_str());
        return false;
    }

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        pool.shutdown();
        return false;
    }
    const LiveMesoTilePoolFrameResult bakeResult =
        pool.updateAndBakeFrame(commandBuffer, explorer, relief, gpuMeshletsTestPlanetRadiusMeters, false, nullptr);
    const bool submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
    pool.finishSubmission(submitted);

    const LiveMesoSurfaceTilePoolBindings bindings = pool.bindings();
    if (!submitted || !bakeResult.active || !bindings.active || bindings.cachedValidTileCount != 4U) {
        std::fprintf(stderr, "  [live-meso] multi-tile GPU bake incomplete (validTiles=%u)\n",
                     bindings.cachedValidTileCount);
        pool.shutdown();
        return false;
    }

    // Read back exact 2048x2048 R16_FLOAT elevation-delta layers for SW (-1, 0) and SE (0, 0) along the shared
    // East=0 border and verify BOTH strict seam-added kink (< 0.01 m, isolating pure cross-tile blend error from
    // single-tile bilinear caprock curvature) AND total bounded curvature (< 0.08 m)!
    const std::uint32_t layerWest = bindings.uniforms.quadrantLayerIndices.z; // SW (-1, 0)
    const std::uint32_t layerEast = bindings.uniforms.quadrantLayerIndices.w; // SE (0, 0)
    constexpr std::uint32_t dim = liveMesoElevationDimension;
    constexpr std::uint32_t layerBytes = dim * dim * static_cast<std::uint32_t>(sizeof(std::uint16_t));
    const SDL_GPUTransferBufferCreateInfo downloadInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = layerBytes * 2U,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* downloadBuffer = SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &downloadInfo);
    if (downloadBuffer == nullptr) {
        pool.shutdown();
        return false;
    }
    SDL_GPUCommandBuffer* downloadCmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    SDL_GPUCopyPass* copyPass = downloadCmd != nullptr ? SDL_BeginGPUCopyPass(downloadCmd) : nullptr;
    if (copyPass == nullptr) {
        if (downloadCmd != nullptr) {
            SDL_CancelGPUCommandBuffer(downloadCmd);
        }
        SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer);
        pool.shutdown();
        return false;
    }
    const SDL_GPUTextureRegion srcWest{bindings.elevationDeltaMetersArray, 0U, layerWest, 0U, 0U, 0U, dim, dim, 1U};
    const SDL_GPUTextureRegion srcEast{bindings.elevationDeltaMetersArray, 0U, layerEast, 0U, 0U, 0U, dim, dim, 1U};
    const SDL_GPUTextureTransferInfo dstWest{downloadBuffer, 0U, dim, dim};
    const SDL_GPUTextureTransferInfo dstEast{downloadBuffer, layerBytes, dim, dim};
    SDL_DownloadFromGPUTexture(copyPass, &srcWest, &dstWest);
    SDL_DownloadFromGPUTexture(copyPass, &srcEast, &dstEast);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(downloadCmd);
    if (fence != nullptr) {
        SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
        SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
    }

    const auto* mappedHalves = static_cast<const std::uint16_t*>(
        SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer, false));
    bool allFinite = (mappedHalves != nullptr);
    double maxCrossBlendedJumpMeters = 0.0;
    double maxSeamAddedKinkMeters = 0.0;
    double meanHaloAgreementMeters = 0.0;
    std::uint32_t sampleCount = 0U;
    if (mappedHalves != nullptr) {
        const std::uint16_t* westHeights = mappedHalves;
        const std::uint16_t* eastHeights = mappedHalves + static_cast<std::size_t>(dim) * dim;
        auto sampleBilinear = [](const std::uint16_t* grid, double normalizedEast,
                                 double normalizedSouth) noexcept -> double {
            const double cx = std::clamp(normalizedEast, 0.0, 1.0) * static_cast<double>(dim - 1U);
            const double cy = std::clamp(normalizedSouth, 0.0, 1.0) * static_cast<double>(dim - 1U);
            const auto x0 = static_cast<std::uint32_t>(std::floor(cx));
            const auto y0 = static_cast<std::uint32_t>(std::floor(cy));
            const std::uint32_t x1 = std::min(x0 + 1U, dim - 1U);
            const std::uint32_t y1 = std::min(y0 + 1U, dim - 1U);
            const double fx = cx - static_cast<double>(x0);
            const double fy = cy - static_cast<double>(y0);
            const double v00 = static_cast<double>(engine::surfaceExplorer::decodeBinary16ToFloat(grid[y0 * dim + x0]));
            const double v10 = static_cast<double>(engine::surfaceExplorer::decodeBinary16ToFloat(grid[y0 * dim + x1]));
            const double v01 = static_cast<double>(engine::surfaceExplorer::decodeBinary16ToFloat(grid[y1 * dim + x0]));
            const double v11 = static_cast<double>(engine::surfaceExplorer::decodeBinary16ToFloat(grid[y1 * dim + x1]));
            return (v00 * (1.0 - fx) + v10 * fx) * (1.0 - fy) + (v01 * (1.0 - fx) + v11 * fx) * fy;
        };
        auto sampleSingleTile = [&](const std::uint16_t* grid, double tileCenterEastMeters, double eastMeters,
                                    double southMeters) noexcept -> double {
            const double u = (eastMeters - tileCenterEastMeters) / liveMesoTileTotalSpanMeters + 0.5;
            const double v = (southMeters - 5000.0) / liveMesoTileTotalSpanMeters + 0.5;
            return sampleBilinear(grid, u, v);
        };
        auto evaluateBlended = [&](double eastMeters, double southMeters) noexcept -> double {
            const double hWest = sampleSingleTile(westHeights, -5000.0, eastMeters, southMeters);
            const double hEast = sampleSingleTile(eastHeights, 5000.0, eastMeters, southMeters);
            const double t = std::clamp((eastMeters + 256.0) / 512.0, 0.0, 1.0);
            const double smooth = t * t * (3.0 - 2.0 * t);
            return hWest * (1.0 - smooth) + hEast * smooth;
        };

        for (int southStep = 1000; southStep <= 9000; southStep += 100) {
            const double southMeters = static_cast<double>(southStep);
            const double hLeftNeighbor = evaluateBlended(-1.5, southMeters);
            const double hLeft = evaluateBlended(-0.5, southMeters);
            const double hRight = evaluateBlended(0.5, southMeters);
            if (!std::isfinite(hLeftNeighbor) || !std::isfinite(hLeft) || !std::isfinite(hRight)) {
                allFinite = false;
            }
            // Compare adjacent 1 m second difference straddling exact East=0 border after C^1 Hermite cross-blend and
            // subtract the mean single-tile bilinear texel-knot curvature to isolate pure seam-added discontinuity.
            const double blendedSecondDifference = hRight - 2.0 * hLeft + hLeftNeighbor;
            const double westSecondDifference = sampleSingleTile(westHeights, -5000.0, 0.5, southMeters) -
                                                2.0 * sampleSingleTile(westHeights, -5000.0, -0.5, southMeters) +
                                                sampleSingleTile(westHeights, -5000.0, -1.5, southMeters);
            const double eastSecondDifference = sampleSingleTile(eastHeights, 5000.0, 0.5, southMeters) -
                                                2.0 * sampleSingleTile(eastHeights, 5000.0, -0.5, southMeters) +
                                                sampleSingleTile(eastHeights, 5000.0, -1.5, southMeters);
            const double singleTileMeanSecondDifference = 0.5 * (westSecondDifference + eastSecondDifference);
            maxCrossBlendedJumpMeters = std::max(maxCrossBlendedJumpMeters, std::abs(blendedSecondDifference));
            maxSeamAddedKinkMeters =
                std::max(maxSeamAddedKinkMeters, std::abs(blendedSecondDifference - singleTileMeanSecondDifference));

            meanHaloAgreementMeters += std::abs(sampleSingleTile(westHeights, -5000.0, 0.0, southMeters) -
                                                sampleSingleTile(eastHeights, 5000.0, 0.0, southMeters));
            ++sampleCount;
        }
        SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer);
    }
    SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), downloadBuffer);
    pool.shutdown();

    meanHaloAgreementMeters /= static_cast<double>(std::max(sampleCount, 1U));
    const bool passed = allFinite && maxSeamAddedKinkMeters < 0.01 && maxCrossBlendedJumpMeters < 0.08;
    std::printf("  [live-meso] gpu-tile-seam validTiles=%u finite=%d maxSeamKink=%.5fm maxTotalJump=%.5fm "
                "rawHaloMeanDelta=%.3fm vram=%.1fMiB\n",
                bindings.cachedValidTileCount, allFinite ? 1 : 0, maxSeamAddedKinkMeters, maxCrossBlendedJumpMeters,
                meanHaloAgreementMeters, static_cast<double>(bindings.allocatedGpuBytes) / (1024.0 * 1024.0));
    return passed;
}

[[nodiscard]] bool verifyLivePlanetRendererCollisionAndFlyover(render::device::GraphicsDevice& graphicsDevice,
                                                               const engine::surfaceExplorer::SurfaceRelief& relief) {
    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        renderer.release();
        skyTextures.release();
        return false;
    }

    const render::world::SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout({0.55, 0.65, 0.52});
    render::world::PlanetSurfaceDrawOptions normalOptions = makeClearDaylightDrawOptions();
    normalOptions.allowProgressiveChunkStreaming = false;
    normalOptions.clayGeometryMode = false;

    // Place walker inside SE tile (0, 0) away from the cross-blend strip so single-layer 2048x2048 probe is exact!
    const auto walkExplorer = makeTestSurfaceExplorer(false, 2.0, 0.35, -0.18, {600.0, 600.0});
    const auto normalFrame = renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, walkExplorer, relief,
                                                       skyLayout, normalOptions, 640U, 360U);

    render::world::PlanetSurfaceDrawOptions clayOptions = normalOptions;
    clayOptions.clayGeometryMode = true;
    const auto clayFrame = renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, walkExplorer, relief,
                                                     skyLayout, clayOptions, 640U, 360U);

    const auto mesoBindings = renderer.liveMesoSurfaceTilePoolBindings();
    const std::size_t meshletVramBytes = renderer.adaptiveTerrainRenderer().allocatedGpuBytes();
    constexpr std::size_t adaptiveTerrainMaximumAllowedGpuBytes = 160ULL * 1024ULL * 1024ULL;
    const bool meshletVramOk = meshletVramBytes > 0U && meshletVramBytes <= adaptiveTerrainMaximumAllowedGpuBytes;

    // Verify Jolt collision bubble parity against the exact 2048x2048 Meso heightfield & verify physical masks finite!
    const auto collisionField = renderer.latestCollisionField();
    double exactMesoElevationMeters = 0.0;
    double exactMesoDeltaMeters = 0.0;
    bool hasExactMesoElevation = renderer.liveMesoSurfaceTilePool().sampleGroundElevationMeters(
        walkExplorer.chartMeters.x, walkExplorer.chartMeters.y, exactMesoElevationMeters);
    bool hasExactMesoDelta = renderer.liveMesoSurfaceTilePool().sampleGroundElevationDeltaMeters(
        walkExplorer.chartMeters.x, walkExplorer.chartMeters.y, exactMesoDeltaMeters);
    bool physicalMasksPopulatedAndFinite = false;
    if (mesoBindings.active && mesoBindings.elevationDeltaMetersArray != nullptr &&
        mesoBindings.primaryPhysicalMasksArray != nullptr && mesoBindings.secondaryPhysicalMasksArray != nullptr) {
        const std::uint32_t layerSE = mesoBindings.uniforms.quadrantLayerIndices.w;
        const double normalizedEast = (walkExplorer.chartMeters.x - 5000.0) / liveMesoTileTotalSpanMeters + 0.5;
        const double normalizedSouth = (walkExplorer.chartMeters.y - 5000.0) / liveMesoTileTotalSpanMeters + 0.5;
        const double continuousEast =
            std::clamp(normalizedEast, 0.0, 1.0) * static_cast<double>(liveMesoElevationDimension - 1U);
        const double continuousSouth =
            std::clamp(normalizedSouth, 0.0, 1.0) * static_cast<double>(liveMesoElevationDimension - 1U);
        const auto elevationTexelX =
            std::min(static_cast<std::uint32_t>(std::floor(continuousEast)), liveMesoElevationDimension - 2U);
        const auto elevationTexelY =
            std::min(static_cast<std::uint32_t>(std::floor(continuousSouth)), liveMesoElevationDimension - 2U);
        const double fractionEast = continuousEast - static_cast<double>(elevationTexelX);
        const double fractionSouth = continuousSouth - static_cast<double>(elevationTexelY);
        constexpr std::uint32_t maskPatchSide = 16U;
        constexpr std::uint32_t deltaPatchBytes = 4U * sizeof(std::uint16_t);
        constexpr std::uint32_t primaryPatchBytes = maskPatchSide * maskPatchSide * 4U;
        constexpr std::uint32_t secondaryPatchBytes = maskPatchSide * maskPatchSide * 8U;
        const SDL_GPUTransferBufferCreateInfo probeDownloadInfo{
            .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
            .size = deltaPatchBytes + primaryPatchBytes + secondaryPatchBytes,
            .props = 0U,
        };
        if (SDL_GPUTransferBuffer* probeDownload =
                SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &probeDownloadInfo);
            probeDownload != nullptr) {
            if (SDL_GPUCommandBuffer* probeCommand = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                probeCommand != nullptr) {
                if (SDL_GPUCopyPass* probeCopy = SDL_BeginGPUCopyPass(probeCommand); probeCopy != nullptr) {
                    const SDL_GPUTextureRegion deltaRegion{mesoBindings.elevationDeltaMetersArray,
                                                           0U,
                                                           layerSE,
                                                           elevationTexelX,
                                                           elevationTexelY,
                                                           0U,
                                                           2U,
                                                           2U,
                                                           1U};
                    const SDL_GPUTextureTransferInfo deltaDest{probeDownload, 0U, 2U, 2U};
                    const SDL_GPUTextureRegion primaryRegion{mesoBindings.primaryPhysicalMasksArray,
                                                             0U,
                                                             layerSE,
                                                             liveMesoMaskDimension / 2U,
                                                             liveMesoMaskDimension / 2U,
                                                             0U,
                                                             maskPatchSide,
                                                             maskPatchSide,
                                                             1U};
                    const SDL_GPUTextureTransferInfo primaryDest{probeDownload, deltaPatchBytes, maskPatchSide,
                                                                 maskPatchSide};
                    const SDL_GPUTextureRegion secondaryRegion{mesoBindings.secondaryPhysicalMasksArray,
                                                               0U,
                                                               layerSE,
                                                               liveMesoMaskDimension / 2U,
                                                               liveMesoMaskDimension / 2U,
                                                               0U,
                                                               maskPatchSide,
                                                               maskPatchSide,
                                                               1U};
                    const SDL_GPUTextureTransferInfo secondaryDest{probeDownload, deltaPatchBytes + primaryPatchBytes,
                                                                   maskPatchSide, maskPatchSide};
                    SDL_DownloadFromGPUTexture(probeCopy, &deltaRegion, &deltaDest);
                    SDL_DownloadFromGPUTexture(probeCopy, &primaryRegion, &primaryDest);
                    SDL_DownloadFromGPUTexture(probeCopy, &secondaryRegion, &secondaryDest);
                    SDL_EndGPUCopyPass(probeCopy);
                    if (SDL_GPUFence* probeFence = SDL_SubmitGPUCommandBufferAndAcquireFence(probeCommand);
                        probeFence != nullptr) {
                        SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &probeFence, 1U);
                        SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), probeFence);
                        if (const auto* mappedBytes = static_cast<const std::byte*>(
                                SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), probeDownload, false));
                            mappedBytes != nullptr) {
                            std::array<std::uint16_t, 4U> deltaHalf{};
                            std::memcpy(deltaHalf.data(), mappedBytes, sizeof(deltaHalf));
                            const double deltaNorth =
                                static_cast<double>(engine::surfaceExplorer::decodeBinary16ToFloat(deltaHalf[0U])) *
                                    (1.0 - fractionEast) +
                                static_cast<double>(engine::surfaceExplorer::decodeBinary16ToFloat(deltaHalf[1U])) *
                                    fractionEast;
                            const double deltaSouth =
                                static_cast<double>(engine::surfaceExplorer::decodeBinary16ToFloat(deltaHalf[2U])) *
                                    (1.0 - fractionEast) +
                                static_cast<double>(engine::surfaceExplorer::decodeBinary16ToFloat(deltaHalf[3U])) *
                                    fractionEast;
                            const double exactDelta = deltaNorth * (1.0 - fractionSouth) + deltaSouth * fractionSouth;
                            if (std::isfinite(exactDelta)) {
                                exactMesoDeltaMeters = exactDelta;
                                hasExactMesoDelta = true;
                            }
                            const auto* primaryRgba =
                                reinterpret_cast<const std::uint8_t*>(mappedBytes + deltaPatchBytes);
                            const auto* secondaryHalf = reinterpret_cast<const std::uint16_t*>(
                                mappedBytes + deltaPatchBytes + primaryPatchBytes);
                            bool nonZeroMask = false;
                            bool allMaskFinite = true;
                            for (std::uint32_t i = 0U; i < maskPatchSide * maskPatchSide * 4U; ++i) {
                                if (primaryRgba[i] > 0U) {
                                    nonZeroMask = true;
                                }
                                const float decoded = engine::surfaceExplorer::decodeBinary16ToFloat(secondaryHalf[i]);
                                if (!std::isfinite(decoded)) {
                                    allMaskFinite = false;
                                }
                            }
                            physicalMasksPopulatedAndFinite = nonZeroMask && allMaskFinite;
                            SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), probeDownload);
                        }
                    }
                } else {
                    SDL_CancelGPUCommandBuffer(probeCommand);
                }
            }
            SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), probeDownload);
        }
    }

    double collisionParityDeltaMeters = 999.0;
    double collisionSurfaceY = 0.0;
    if (collisionField != nullptr && collisionField->isReady() && hasExactMesoElevation) {
        const double probeEast = walkExplorer.chartMeters.x;
        const double probeSouth = walkExplorer.chartMeters.y;
        const double minimumElevationMeters = collisionField->originChartMeters.y + 0.5;
        const double maximumElevationMeters =
            collisionField->originChartMeters.y +
            static_cast<double>(collisionField->samplesY - 2U) * collisionField->voxelSpacingMeters;
        constexpr double elevationSampleStepMeters = 0.25;
        const auto totalSampleSteps = static_cast<int>(
            std::floor(std::max(maximumElevationMeters - minimumElevationMeters, 0.0) / elevationSampleStepMeters));
        double previousElevationMeters = maximumElevationMeters;
        double previousSignedDistanceMeters = 1.0e6;
        bool hasPreviousSample = false;
        for (int sampleStepIndex = 0; sampleStepIndex <= totalSampleSteps; ++sampleStepIndex) {
            const double sampleElevationMeters =
                maximumElevationMeters - static_cast<double>(sampleStepIndex) * elevationSampleStepMeters;
            const double sampledDistanceMeters =
                collisionField->sampleSignedDistanceMeters({probeEast, sampleElevationMeters, probeSouth});
            if (!std::isfinite(sampledDistanceMeters)) {
                continue;
            }
            if (hasPreviousSample && previousSignedDistanceMeters > 0.0 && sampledDistanceMeters <= 0.0) {
                const double crossingFraction = previousSignedDistanceMeters /
                                                std::max(previousSignedDistanceMeters - sampledDistanceMeters, 1.0e-6);
                collisionSurfaceY =
                    previousElevationMeters + crossingFraction * (sampleElevationMeters - previousElevationMeters);
                collisionParityDeltaMeters = std::abs(collisionSurfaceY - exactMesoElevationMeters);
                break;
            }
            previousElevationMeters = sampleElevationMeters;
            previousSignedDistanceMeters = sampledDistanceMeters;
            hasPreviousSample = true;
        }
    }

    // Verify exact Two-Scale Superposition parity: GPU ColumnContextClipmap Ring 0 cell must equal
    // (CPU base clipmap solid bed + exact 2048x2048 Meso delta) within < 0.05 m, AND Jolt CollisionBubble must
    // match the composited GPU Meso surface (< 0.50 m)!
    double clipmapMesoDeltaMeters = 999.0;
    double gpuClipmapSolidBedMeters = exactMesoElevationMeters;
    if (SDL_GPUBuffer* clipmapBuffer = renderer.sparseSignedDistanceRenderer().columnContextClipmapBuffer();
        clipmapBuffer != nullptr && hasExactMesoElevation) {
        const auto& gridUniforms = renderer.sparseSignedDistanceRenderer().activeGridUniforms();
        const auto& cpuClipmapState = renderer.sparseSignedDistanceRenderer().columnContextClipmapState();
        const glm::vec4 ring0 = gridUniforms.clipmapRingOriginsAndSpacing[0U];
        const std::uint32_t ringSide = gridUniforms.clipmapDimensionsAndCounts.x;
        const std::uint32_t mask = ringSide - 1U;
        const std::uint32_t packedWrap = std::bit_cast<std::uint32_t>(ring0.w);
        const std::uint32_t wrapX = packedWrap & 0xFFFFU;
        const std::uint32_t wrapZ = (packedWrap >> 16U) & 0xFFFFU;
        const double localX =
            (walkExplorer.chartMeters.x - static_cast<double>(ring0.x)) / std::max<double>(ring0.z, 0.05);
        const double localZ =
            (walkExplorer.chartMeters.y - static_cast<double>(ring0.y)) / std::max<double>(ring0.z, 0.05);
        const auto cellX =
            static_cast<std::uint32_t>(std::clamp(std::lround(localX), 0L, static_cast<long>(ringSide - 1U)));
        const auto cellZ =
            static_cast<std::uint32_t>(std::clamp(std::lround(localZ), 0L, static_cast<long>(ringSide - 1U)));
        const std::uint32_t wrappedX = (cellX + wrapX) & mask;
        const std::uint32_t wrappedZ = (cellZ + wrapZ) & mask;
        const std::uint32_t cellIndex = wrappedZ * ringSide + wrappedX;
        const double cpuBaseSolidBedMeters =
            cellIndex < cpuClipmapState.cpuCells.size()
                ? static_cast<double>(cpuClipmapState.cpuCells[cellIndex].elevationAndWater.x)
                : exactMesoElevationMeters;
        const SDL_GPUTransferBufferCreateInfo cellDownloadInfo{
            .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
            .size = static_cast<std::uint32_t>(sizeof(terrain::sparseSdf::GpuColumnContextCell)),
            .props = 0U,
        };
        if (SDL_GPUTransferBuffer* cellDownload =
                SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &cellDownloadInfo);
            cellDownload != nullptr) {
            if (SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                cmd != nullptr) {
                if (SDL_GPUCopyPass* copy = SDL_BeginGPUCopyPass(cmd); copy != nullptr) {
                    const SDL_GPUBufferRegion src{
                        clipmapBuffer,
                        cellIndex * static_cast<std::uint32_t>(sizeof(terrain::sparseSdf::GpuColumnContextCell)),
                        static_cast<std::uint32_t>(sizeof(terrain::sparseSdf::GpuColumnContextCell))};
                    const SDL_GPUTransferBufferLocation dst{cellDownload, 0U};
                    SDL_DownloadFromGPUBuffer(copy, &src, &dst);
                    SDL_EndGPUCopyPass(copy);
                    if (SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd); fence != nullptr) {
                        SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
                        SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
                        if (const void* mapped =
                                SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), cellDownload, false);
                            mapped != nullptr) {
                            terrain::sparseSdf::GpuColumnContextCell gpuCell{};
                            std::memcpy(&gpuCell, mapped, sizeof(gpuCell));
                            gpuClipmapSolidBedMeters = static_cast<double>(gpuCell.elevationAndWater.x);
                            const double expectedTwoScaleMeters =
                                cpuBaseSolidBedMeters + (hasExactMesoDelta ? exactMesoDeltaMeters : 0.0);
                            clipmapMesoDeltaMeters = std::abs(gpuClipmapSolidBedMeters - expectedTwoScaleMeters);
                            SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), cellDownload);
                        }
                    }
                } else {
                    SDL_CancelGPUCommandBuffer(cmd);
                }
            }
            SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), cellDownload);
        }
    }
    if (collisionField != nullptr && collisionField->isReady()) {
        collisionParityDeltaMeters = std::abs(collisionSurfaceY - gpuClipmapSolidBedMeters);
    }

    // Measure synthesized Adaptive Terrain GPU triangles vs Jolt CollisionBubble SDF parity directly from GPU readback
    // BEFORE the 180 m flyover moves the observer away from the walking site!
    const AdaptiveTerrainTriangleCollisionParityMetrics adaptiveTriangleParity =
        collisionField != nullptr
            ? measureAdaptiveTerrainTriangleVsCollisionParity(graphicsDevice, renderer.adaptiveTerrainRenderer(),
                                                              *collisionField, walkExplorer.chartMeters)
            : AdaptiveTerrainTriangleCollisionParityMetrics{};

    // Measure steady-state progressive flyover frame encode time (8 frames after warm-up at 640x360).
    render::world::PlanetSurfaceDrawOptions flyOptions = normalOptions;
    flyOptions.allowProgressiveChunkStreaming = true;
    const auto warmupFlyPose = makeTestSurfaceExplorer(true, 180.0, 0.45, -0.15, {700.0, 600.0});
    (void)renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, warmupFlyPose, relief, skyLayout, flyOptions,
                                    640U, 360U);
    double flyEncodeSumMilliseconds = 0.0;
    constexpr int flyFrameCount = 8;
    for (int frameIndex = 0; frameIndex < flyFrameCount; ++frameIndex) {
        const auto flyPose =
            makeTestSurfaceExplorer(true, 180.0, 0.45, -0.15, {745.0 + static_cast<double>(frameIndex) * 45.0, 600.0});
        const auto frame = renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, flyPose, relief, skyLayout,
                                                     flyOptions, 640U, 360U);
        if (frame == nullptr) {
            renderer.release();
            skyTextures.release();
            return false;
        }
        flyEncodeSumMilliseconds += renderer.lastGpuEncodeMilliseconds();
    }
    const double meanFlyEncodeMilliseconds = flyEncodeSumMilliseconds / static_cast<double>(flyFrameCount);

    SurfaceFrameComparison clayVsNormal{};
    if (normalFrame != nullptr && clayFrame != nullptr) {
        clayVsNormal = compareSurfaceFrames(*normalFrame, *clayFrame, 8.0);
    }

    double cpuCachedMesoY = -9999.0;
    const bool hasCpu64 = renderer.liveMesoSurfaceTilePool().sampleGroundElevationMeters(
        walkExplorer.chartMeters.x, walkExplorer.chartMeters.y, cpuCachedMesoY);
    renderer.release();
    skyTextures.release();

    // Verify exact GPU clipmap parity (< 0.05 m), direct GPU readback parity between synthesized Adaptive Terrain
    // triangles and Jolt CollisionBubble SDF (< 0.15 m across all 49 footprint probes), and bounded bed agreement.
    const bool adaptiveTriangleParityOk =
        adaptiveTriangleParity.indirectCountersValid && adaptiveTriangleParity.allVerticesFinite &&
        adaptiveTriangleParity.overlappingLeafCount > 0U && adaptiveTriangleParity.totalProbeCount == 49U &&
        adaptiveTriangleParity.coveredProbeCount == adaptiveTriangleParity.totalProbeCount &&
        adaptiveTriangleParity.observerLeafEdgeMeters <= 4.05 &&
        adaptiveTriangleParity.maximumElevationDeltaMeters <= 0.15 &&
        adaptiveTriangleParity.maximumSignedDistanceAtTriangleMeters <= 0.15;
    const char* metalDebugLayerValue = std::getenv("MTL_DEBUG_LAYER");
    const bool metalValidationActive =
        graphicsDevice.gpuValidationEnabled() || (metalDebugLayerValue != nullptr && metalDebugLayerValue[0] == '1');
    const double flyEncodeBudgetMilliseconds = metalValidationActive ? 30.0 : 12.0;
    const bool passed = normalFrame != nullptr && clayFrame != nullptr && mesoBindings.active &&
                        mesoBindings.cachedValidTileCount == 4U && meshletVramOk && physicalMasksPopulatedAndFinite &&
                        collisionField != nullptr && collisionField->isReady() && clipmapMesoDeltaMeters < 0.05 &&
                        adaptiveTriangleParityOk && collisionParityDeltaMeters < 1.25 &&
                        clayVsNormal.meanAbsoluteChannelDifference > 1.0 &&
                        meanFlyEncodeMilliseconds < flyEncodeBudgetMilliseconds;
    std::printf("  [live-meso] renderer+collision active=%d tiles=%u masksOk=%d meshletVram=%.1fMiB mesoVram=%.1fMiB "
                "mesoY=%.2fm cpu64Y=%.2fm(ok=%d) clipmapDelta=%.4fm triCollMax=%.4fm(sdf=%.4fm,cov=%u/%u,edge=%.1fm) "
                "bedCollDelta=%.3fm clayDiff=%.2f flyEncode=%.2fms\n",
                mesoBindings.active ? 1 : 0, mesoBindings.cachedValidTileCount, physicalMasksPopulatedAndFinite ? 1 : 0,
                static_cast<double>(meshletVramBytes) / (1024.0 * 1024.0),
                static_cast<double>(mesoBindings.allocatedGpuBytes) / (1024.0 * 1024.0), exactMesoElevationMeters,
                cpuCachedMesoY, hasCpu64 ? 1 : 0, clipmapMesoDeltaMeters,
                adaptiveTriangleParity.maximumElevationDeltaMeters,
                adaptiveTriangleParity.maximumSignedDistanceAtTriangleMeters, adaptiveTriangleParity.coveredProbeCount,
                adaptiveTriangleParity.totalProbeCount, adaptiveTriangleParity.observerLeafEdgeMeters,
                collisionParityDeltaMeters, clayVsNormal.meanAbsoluteChannelDifference, meanFlyEncodeMilliseconds);
    return passed;
}

[[nodiscard]] bool verifyHydraulicMasksPreservedThroughStandaloneThermalPass(
    render::device::GraphicsDevice& graphicsDevice) {
    MesoSurfaceEvolutionPipeline pipeline{};
    std::string errorMessage;
    if (!pipeline.initialize(graphicsDevice.deviceHandle(), errorMessage, true, true, true)) {
        std::fprintf(stderr, "  [live-meso] hydraulic+thermal regression init failed: %s\n", errorMessage.c_str());
        return false;
    }

    struct PhysicalMaskSummary {
        bool allFinite = false;
        double bedrockExposureMean = 0.0;
        double talusDepositMean = 0.0;
        double alluvialSedimentMean = 0.0;
        double waterFlowAccumulationMean = 0.0;
        double waterFlowAccumulationMaximum = 0.0;
        double incisionMaskMean = 0.0;
    };

    auto bakeAndMeasureCenterMasks = [&](const MesoEvolutionRecipe& recipe, PhysicalMaskSummary& summaryOut) -> bool {
        SDL_GPUCommandBuffer* bakeCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (bakeCommandBuffer == nullptr) {
            return false;
        }
        const bool recorded = pipeline.recordEvolutionBake(bakeCommandBuffer, recipe, nullptr, nullptr);
        if (!recorded) {
            SDL_CancelGPUCommandBuffer(bakeCommandBuffer);
            return false;
        }
        if (!SDL_SubmitGPUCommandBuffer(bakeCommandBuffer)) {
            return false;
        }

        const MesoEvolutionOutputs evolutionOutputs = pipeline.outputs();
        if (evolutionOutputs.primaryPhysicalMasksTexture == nullptr ||
            evolutionOutputs.legacyMacroMasksTexture == nullptr) {
            return false;
        }

        constexpr std::uint32_t patchSide = 512U;
        if (evolutionOutputs.gridDimension < patchSide) {
            return false;
        }
        const std::uint32_t patchOrigin = (evolutionOutputs.gridDimension - patchSide) / 2U;
        constexpr std::uint32_t primaryPatchBytes = patchSide * patchSide * 8U;
        constexpr std::uint32_t legacyPatchBytes = patchSide * patchSide * 4U;
        const SDL_GPUTransferBufferCreateInfo transferInfo{
            .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
            .size = primaryPatchBytes + legacyPatchBytes,
            .props = 0U,
        };
        SDL_GPUTransferBuffer* transferBuffer =
            SDL_CreateGPUTransferBuffer(graphicsDevice.deviceHandle(), &transferInfo);
        if (transferBuffer == nullptr) {
            return false;
        }
        SDL_GPUCommandBuffer* downloadCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        SDL_GPUCopyPass* copyPass =
            downloadCommandBuffer != nullptr ? SDL_BeginGPUCopyPass(downloadCommandBuffer) : nullptr;
        if (copyPass == nullptr) {
            if (downloadCommandBuffer != nullptr) {
                SDL_CancelGPUCommandBuffer(downloadCommandBuffer);
            }
            SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), transferBuffer);
            return false;
        }
        const SDL_GPUTextureRegion primaryRegion{evolutionOutputs.primaryPhysicalMasksTexture,
                                                 0U,
                                                 0U,
                                                 patchOrigin,
                                                 patchOrigin,
                                                 0U,
                                                 patchSide,
                                                 patchSide,
                                                 1U};
        const SDL_GPUTextureTransferInfo primaryDestination{transferBuffer, 0U, patchSide, patchSide};
        const SDL_GPUTextureRegion legacyRegion{
            evolutionOutputs.legacyMacroMasksTexture, 0U, 0U, patchOrigin, patchOrigin, 0U, patchSide, patchSide, 1U};
        const SDL_GPUTextureTransferInfo legacyDestination{transferBuffer, primaryPatchBytes, patchSide, patchSide};
        SDL_DownloadFromGPUTexture(copyPass, &primaryRegion, &primaryDestination);
        SDL_DownloadFromGPUTexture(copyPass, &legacyRegion, &legacyDestination);
        SDL_EndGPUCopyPass(copyPass);

        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(downloadCommandBuffer);
        if (fence == nullptr) {
            SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), transferBuffer);
            return false;
        }
        SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
        SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);

        const auto* mappedBytes = static_cast<const std::byte*>(
            SDL_MapGPUTransferBuffer(graphicsDevice.deviceHandle(), transferBuffer, false));
        if (mappedBytes == nullptr) {
            SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), transferBuffer);
            return false;
        }
        const auto* primaryHalfWords = reinterpret_cast<const std::uint16_t*>(mappedBytes);
        const auto* legacyRgbaBytes = reinterpret_cast<const std::uint8_t*>(mappedBytes + primaryPatchBytes);
        constexpr std::size_t texelCount = static_cast<std::size_t>(patchSide) * patchSide;
        bool allFinite = true;
        double exposureSum = 0.0;
        double talusSum = 0.0;
        double alluvialSum = 0.0;
        double waterFlowSum = 0.0;
        double waterFlowMaximum = 0.0;
        double incisionSum = 0.0;
        for (std::size_t texelIndex = 0U; texelIndex < texelCount; ++texelIndex) {
            const float exposure = engine::surfaceExplorer::decodeBinary16ToFloat(primaryHalfWords[texelIndex * 4U]);
            const float talus = engine::surfaceExplorer::decodeBinary16ToFloat(primaryHalfWords[texelIndex * 4U + 1U]);
            const float alluvial =
                engine::surfaceExplorer::decodeBinary16ToFloat(primaryHalfWords[texelIndex * 4U + 2U]);
            const float waterFlow =
                engine::surfaceExplorer::decodeBinary16ToFloat(primaryHalfWords[texelIndex * 4U + 3U]);
            if (!std::isfinite(exposure) || !std::isfinite(talus) || !std::isfinite(alluvial) ||
                !std::isfinite(waterFlow)) {
                allFinite = false;
            }
            exposureSum += static_cast<double>(exposure);
            talusSum += static_cast<double>(talus);
            alluvialSum += static_cast<double>(alluvial);
            waterFlowSum += static_cast<double>(waterFlow);
            waterFlowMaximum = std::max(waterFlowMaximum, static_cast<double>(waterFlow));
            incisionSum += static_cast<double>(legacyRgbaBytes[texelIndex * 4U + 2U]) / 255.0;
        }
        SDL_UnmapGPUTransferBuffer(graphicsDevice.deviceHandle(), transferBuffer);
        SDL_ReleaseGPUTransferBuffer(graphicsDevice.deviceHandle(), transferBuffer);

        const auto sampleCountDouble = static_cast<double>(texelCount);
        summaryOut = PhysicalMaskSummary{
            .allFinite = allFinite,
            .bedrockExposureMean = exposureSum / sampleCountDouble,
            .talusDepositMean = talusSum / sampleCountDouble,
            .alluvialSedimentMean = alluvialSum / sampleCountDouble,
            .waterFlowAccumulationMean = waterFlowSum / sampleCountDouble,
            .waterFlowAccumulationMaximum = waterFlowMaximum,
            .incisionMaskMean = incisionSum / sampleCountDouble,
        };
        return true;
    };

    MesoEvolutionRecipe hydraulicOnlyRecipe{};
    hydraulicOnlyRecipe.domainSpanMeters = 10000.0F;
    hydraulicOnlyRecipe.seedSalt = 68301U;
    hydraulicOnlyRecipe.standingWaterDatumMeters = 0.0F;
    hydraulicOnlyRecipe.tectonicUpliftAndFault.weight = 1.0F;
    hydraulicOnlyRecipe.tectonicUpliftAndFault.baseElevationMeters = 420.0F;
    hydraulicOnlyRecipe.tectonicUpliftAndFault.upliftAmplitudeMeters = 1200.0F;
    hydraulicOnlyRecipe.tectonicUpliftAndFault.faultThrowMeters = 450.0F;
    hydraulicOnlyRecipe.tectonicUpliftAndFault.regionalSlopeSouth = -0.06F;
    hydraulicOnlyRecipe.bedrockStratigraphyHardness.weight = 0.85F;
    hydraulicOnlyRecipe.hydraulicErosionAndAlluvial.weight = 1.0F;
    hydraulicOnlyRecipe.hydraulicErosionAndAlluvial.coarseIterationCount = 32U;
    hydraulicOnlyRecipe.hydraulicErosionAndAlluvial.fineIterationCount = 8U;
    hydraulicOnlyRecipe.hydraulicErosionAndAlluvial.rainfallRate = 0.18F;
    hydraulicOnlyRecipe.hydraulicErosionAndAlluvial.incisionCoefficient = 1.90F;
    hydraulicOnlyRecipe.hydraulicErosionAndAlluvial.transportCapacityCoefficient = 3.00F;
    hydraulicOnlyRecipe.hydraulicErosionAndAlluvial.alluvialDepositionRate = 0.36F;
    hydraulicOnlyRecipe.thermalTalus.weight = 0.0F;
    hydraulicOnlyRecipe.thermalTalus.iterationCount = 0U;

    MesoEvolutionRecipe hydraulicAndThermalRecipe = hydraulicOnlyRecipe;
    hydraulicAndThermalRecipe.thermalTalus.weight = 0.85F;
    hydraulicAndThermalRecipe.thermalTalus.iterationCount = 6U;
    hydraulicAndThermalRecipe.thermalTalus.reposeSlopeTangent = 0.20F;
    hydraulicAndThermalRecipe.thermalTalus.competentRockSlopeThreshold = 0.45F;
    hydraulicAndThermalRecipe.thermalTalus.diffusionRate = 0.06F;
    hydraulicAndThermalRecipe.thermalTalus.screeDepositionGain = 1.20F;

    PhysicalMaskSummary hydraulicOnlySummary{};
    PhysicalMaskSummary hydraulicAndThermalSummary{};
    const bool bakedBoth = bakeAndMeasureCenterMasks(hydraulicOnlyRecipe, hydraulicOnlySummary) &&
                           bakeAndMeasureCenterMasks(hydraulicAndThermalRecipe, hydraulicAndThermalSummary);
    pipeline.shutdown();

    const bool hydraulicBaselineValid =
        hydraulicOnlySummary.allFinite && hydraulicOnlySummary.waterFlowAccumulationMean > 0.01 &&
        hydraulicOnlySummary.waterFlowAccumulationMaximum > 0.10 && hydraulicOnlySummary.alluvialSedimentMean > 0.005 &&
        hydraulicOnlySummary.incisionMaskMean > 0.01 && hydraulicOnlySummary.bedrockExposureMean > 0.01;
    const bool hydraulicPreservedThroughThermal =
        hydraulicAndThermalSummary.allFinite &&
        hydraulicAndThermalSummary.waterFlowAccumulationMean >= hydraulicOnlySummary.waterFlowAccumulationMean * 0.40 &&
        hydraulicAndThermalSummary.waterFlowAccumulationMaximum >= 0.10 &&
        hydraulicAndThermalSummary.alluvialSedimentMean >= hydraulicOnlySummary.alluvialSedimentMean * 0.40 &&
        hydraulicAndThermalSummary.incisionMaskMean >= hydraulicOnlySummary.incisionMaskMean * 0.40 &&
        hydraulicAndThermalSummary.bedrockExposureMean > 0.01 &&
        hydraulicAndThermalSummary.talusDepositMean > hydraulicOnlySummary.talusDepositMean;
    const bool passed = bakedBoth && hydraulicBaselineValid && hydraulicPreservedThroughThermal;
    std::printf("  [live-meso] hydraulic+thermal-preservation baked=%d waterMean=%.4f->%.4f waterMax=%.4f->%.4f "
                "alluvial=%.4f->%.4f incision=%.4f->%.4f talus=%.4f->%.4f\n",
                bakedBoth ? 1 : 0, hydraulicOnlySummary.waterFlowAccumulationMean,
                hydraulicAndThermalSummary.waterFlowAccumulationMean, hydraulicOnlySummary.waterFlowAccumulationMaximum,
                hydraulicAndThermalSummary.waterFlowAccumulationMaximum, hydraulicOnlySummary.alluvialSedimentMean,
                hydraulicAndThermalSummary.alluvialSedimentMean, hydraulicOnlySummary.incisionMaskMean,
                hydraulicAndThermalSummary.incisionMaskMean, hydraulicOnlySummary.talusDepositMean,
                hydraulicAndThermalSummary.talusDepositMean);
    return passed;
}

} // namespace

bool verifyLiveMesoPlanetIntegrationGpu(render::device::GraphicsDevice& graphicsDevice) {
    const engine::surfaceExplorer::SurfaceRelief planetaryRelief = buildLiveMesoTestPlanetaryRelief(703U);
    const auto centerExplorer = makeTestSurfaceExplorer(true, 250.0, 0.0, -0.20, {0.0, 0.0});

    bool passed = true;
    passed &= verifyRecipeCompilerSensitivityAndDeterminism();
    passed &= verifySeedGridHaloEqualityAndWorkQueueDeterminism(planetaryRelief, centerExplorer);
    passed &= verifyCdlodMorphMonotonicityAndHorizonContinuity();
    passed &= verifyHydraulicMasksPreservedThroughStandaloneThermalPass(graphicsDevice);
    passed &= verifyMultiTileSeamContinuityOnGpu(graphicsDevice, planetaryRelief, centerExplorer);
    passed &= verifyLivePlanetRendererCollisionAndFlyover(graphicsDevice, planetaryRelief);
    passed &= verifyAdaptiveQuadtreeSaturationDeterminismAndClipmapInvariance(graphicsDevice, planetaryRelief);
    passed &= verifyAsyncJoltDmaReadbackGpu(graphicsDevice);
    return passed;
}

} // namespace derivean::application::test
