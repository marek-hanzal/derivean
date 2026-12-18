// Cohesive unified crustal surface relief test suite (899 lines): verifies orbital/surface parity, smooth
// Lipschitz response, crater stratigraphy, Jolt heightfield parity, and diagnostic map layer invariants.
#include "surface-relief/UnifiedSurfaceReliefTests.hpp"
#include "surface-relief/SharedSeed42SnapshotCache.hpp"
#include "surface-relief/StageDiagnosticMapAndVectorTests.hpp"
#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"

#include "jolt/service/JoltLibrary.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/fn/SurfaceSupport.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowThermalSkin.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/InlineCellThermodynamics.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <Jolt/Jolt.h>
#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <numbers>
#include <thread>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceFlowPatch;

[[nodiscard]] std::shared_ptr<const planetRun::Snapshot> buildEvolvedSnapshot(std::uint64_t seed,
                                                                              std::uint32_t surfaceRefinements,
                                                                              std::uint64_t targetStep) {
    planetRun::PlanetRun planetRun{};
    planetRun::Configuration configuration{};
    configuration.seed = seed;
    configuration.surfaceRefinements = surfaceRefinements;
    configuration.stepCount = 4568U;
    configuration.targetStep = targetStep;
    configuration.mixingAmplitude = 0.05;
    if (!planetRun.start(configuration)) {
        return nullptr;
    }
    for (int iteration = 0; iteration < 18000; ++iteration) {
        const auto status = planetRun.read();
        if (status.phase == planetRun::Phase::paused && status.snapshot && status.snapshot->sample) {
            return status.snapshot;
        }
        if (status.phase == planetRun::Phase::failed) {
            const std::uint64_t currentStep =
                (status.snapshot && status.snapshot->sample) ? status.snapshot->sample->time.step : 0U;
            std::fprintf(
                stderr, "[unified-relief] buildEvolvedSnapshot(seed=%llu, L=%u, target=%llu) FAILED at step %llu: %s\n",
                static_cast<unsigned long long>(seed), surfaceRefinements, static_cast<unsigned long long>(targetStep),
                static_cast<unsigned long long>(currentStep), status.error.c_str());
            return nullptr;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    const auto finalStatus = planetRun.read();
    const std::uint64_t finalStep =
        (finalStatus.snapshot && finalStatus.snapshot->sample) ? finalStatus.snapshot->sample->time.step : 0U;
    std::fprintf(stderr,
                 "[unified-relief] buildEvolvedSnapshot(seed=%llu, L=%u, target=%llu) TIMED OUT at step %llu "
                 "(phase=%d)\n",
                 static_cast<unsigned long long>(seed), surfaceRefinements, static_cast<unsigned long long>(targetStep),
                 static_cast<unsigned long long>(finalStep), static_cast<int>(finalStatus.phase));
    return nullptr;
}

[[nodiscard]] glm::dvec3 fibonacciSphereDirection(std::uint32_t index, std::uint32_t count) noexcept {
    const double goldenAngle = std::numbers::pi * (3.0 - std::sqrt(5.0));
    const double coordinateY = 1.0 - (2.0 * (static_cast<double>(index) + 0.5)) / static_cast<double>(count);
    const double ringRadius = std::sqrt(std::max(0.0, 1.0 - coordinateY * coordinateY));
    const double theta = goldenAngle * static_cast<double>(index);
    return glm::normalize(glm::dvec3{std::cos(theta) * ringRadius, coordinateY, std::sin(theta) * ringRadius});
}

[[nodiscard]] bool checkUniformSmoothSphereZeroRelief() {
    constexpr double planetRadiusMeters = 6.371e6;
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, 1.0);
    if (!grid || grid->totalCellCount == 0U) {
        return false;
    }
    const std::size_t cellCount = grid->totalCellCount;
    const std::vector<double> zeroElevations(cellCount, 0.0);
    const std::vector<double> uniformTemperatures(cellCount, 260.0);
    const std::vector<glm::vec3> uniformAlbedos(cellCount, glm::vec3{0.48f, 0.43f, 0.37f});
    const std::vector<float> zeroDamages(cellCount, 0.0f);
    const std::vector<CellStratigraphySummary> emptyStratigraphy(cellCount);

    SurfaceRelief surfaceRelief{};
    surfaceRelief.planetaryCells = std::make_shared<PlanetarySurfaceRelief>(
        buildPlanetarySurfaceRelief(grid, planetRadiusMeters, zeroElevations, uniformTemperatures, uniformAlbedos, true,
                                    zeroElevations, zeroDamages, emptyStratigraphy, true, 1U));
    if (!surfaceRelief.planetaryCells) {
        return false;
    }

    constexpr std::uint32_t probeCount = 262'144U;
    double maximumAbsoluteElevationMeters = 0.0;
    std::uint32_t hint = invalidDelaunayTriangleHint;
    for (std::uint32_t probeIndex = 0U; probeIndex < probeCount; ++probeIndex) {
        const glm::dvec3 direction = fibonacciSphereDirection(probeIndex, probeCount);
        double continuousElevationMeters = 0.0;
        static_cast<void>(sampleSurfaceReliefWithHint(surfaceRelief, direction, hint, &continuousElevationMeters));
        maximumAbsoluteElevationMeters = std::max(maximumAbsoluteElevationMeters, std::abs(continuousElevationMeters));
    }
    std::printf("  [unified-relief] smooth-sphere probes=%u maxAbsElevation=%.9f m\n", probeCount,
                maximumAbsoluteElevationMeters);
    return maximumAbsoluteElevationMeters == 0.0;
}

[[nodiscard]] bool checkFaultRegimeAndMorphologyInvariance(const planetRun::Snapshot& evolvedSnapshot) {
    auto scrambledSnapshot = std::make_shared<planetRun::Snapshot>(evolvedSnapshot);
    if (scrambledSnapshot->tectonicSurface) {
        auto scrambledTectonic =
            std::make_shared<simulation::crustalTectonics::TectonicSurfaceState>(*scrambledSnapshot->tectonicSurface);
        for (std::size_t columnIndex = 0U; columnIndex < scrambledTectonic->columns.size(); ++columnIndex) {
            scrambledTectonic->columns[columnIndex].faultRegime =
                static_cast<simulation::crustalTectonics::FaultRegime>((columnIndex * 3U + 1U) % 4U);
        }
        scrambledSnapshot->tectonicSurface = scrambledTectonic;
    }
    if (scrambledSnapshot->sample && scrambledSnapshot->sample->matter && scrambledSnapshot->sample->matter->grid) {
        const auto& grid = *scrambledSnapshot->sample->matter->grid;
        auto scrambledMemory = std::make_shared<simulation::crustalTectonics::PlanetaryMorphologyMemory>();
        scrambledMemory->revision = 777U;
        scrambledMemory->columns.resize(grid.totalCellCount);
        scrambledMemory->edges.resize(grid.edges.size());
        for (std::size_t columnIndex = 0U; columnIndex < scrambledMemory->columns.size(); ++columnIndex) {
            scrambledMemory->columns[columnIndex].cumulativeVolcanicVolumeCubicMeters = 9.0e15;
            scrambledMemory->columns[columnIndex].cumulativeVolcanicDepositMeters = 12'000.0;
            scrambledMemory->columns[columnIndex].volcanicVentDirectionUnit = grid.cellDirections[columnIndex];
        }
        auto updatedContinuation = scrambledSnapshot->sample->continuation;
        updatedContinuation.morphologyMemory = scrambledMemory;
        scrambledSnapshot->sample =
            std::make_shared<const planetRun::PlanetSampleStore::Sample>(planetRun::PlanetSampleStore::Sample{
                scrambledSnapshot->sample->matter, scrambledSnapshot->sample->time, std::move(updatedContinuation)});
    }

    const auto baselineRelief = prepareSurfaceRelief(evolvedSnapshot);
    const auto scrambledRelief = prepareSurfaceRelief(*scrambledSnapshot);
    if (!baselineRelief || !scrambledRelief || !baselineRelief->planetaryCells || !scrambledRelief->planetaryCells) {
        return false;
    }

    constexpr std::uint32_t probeCount = 4'096U;
    double maximumElevationDifferenceMeters = 0.0;
    double maximumTemperatureDifferenceKelvin = 0.0;
    double maximumAlbedoDifference = 0.0;
    std::uint32_t baselineHint = invalidDelaunayTriangleHint;
    std::uint32_t scrambledHint = invalidDelaunayTriangleHint;
    const regionalCrustCascade::RegionalCascadeSamplingOptions planetaryOptions{
        .anchorDistanceMeters = 100'000.0,
        .forceAuthoritativeStageB = false,
    };
    for (std::uint32_t probeIndex = 0U; probeIndex < probeCount; ++probeIndex) {
        const glm::dvec3 direction = fibonacciSphereDirection(probeIndex, probeCount);
        double baselineElevation = 0.0;
        double scrambledElevation = 0.0;
        const auto baselineSample = sampleSurfaceReliefWithHint(*baselineRelief, direction, baselineHint,
                                                                &baselineElevation, &planetaryOptions);
        const auto scrambledSample = sampleSurfaceReliefWithHint(*scrambledRelief, direction, scrambledHint,
                                                                 &scrambledElevation, &planetaryOptions);
        maximumElevationDifferenceMeters =
            std::max(maximumElevationDifferenceMeters, std::abs(baselineElevation - scrambledElevation));
        maximumTemperatureDifferenceKelvin =
            std::max(maximumTemperatureDifferenceKelvin,
                     std::abs(static_cast<double>(baselineSample.surfaceTemperatureKelvin) -
                              static_cast<double>(scrambledSample.surfaceTemperatureKelvin)));
        const glm::vec3 albedoDelta = glm::abs(baselineSample.matteAlbedoRgb - scrambledSample.matteAlbedoRgb);
        maximumAlbedoDifference =
            std::max<double>(maximumAlbedoDifference, std::max({albedoDelta.x, albedoDelta.y, albedoDelta.z}));
    }
    // Also verify full Stage A + Stage B invariance across a local 4 km x 4 km region.
    const glm::dvec3 localOrigin = fibonacciSphereDirection(probeCount / 3U, probeCount);
    const glm::dvec3 localReference =
        std::abs(localOrigin.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 localEast = glm::normalize(glm::cross(localReference, localOrigin));
    const glm::dvec3 localNorth = glm::normalize(glm::cross(localOrigin, localEast));
    const double radiusMeters = baselineRelief->planetaryCells->referenceRadiusMeters;
    for (int row = -4; row < 4; ++row) {
        for (int column = -4; column < 4; ++column) {
            const glm::dvec3 direction =
                glm::normalize(localOrigin + localEast * ((static_cast<double>(column) * 500.0) / radiusMeters) +
                               localNorth * ((static_cast<double>(row) * 500.0) / radiusMeters));
            double baselineElevation = 0.0;
            double scrambledElevation = 0.0;
            const auto baselineSample =
                sampleSurfaceReliefWithHint(*baselineRelief, direction, baselineHint, &baselineElevation);
            const auto scrambledSample =
                sampleSurfaceReliefWithHint(*scrambledRelief, direction, scrambledHint, &scrambledElevation);
            maximumElevationDifferenceMeters =
                std::max(maximumElevationDifferenceMeters, std::abs(baselineElevation - scrambledElevation));
            maximumTemperatureDifferenceKelvin =
                std::max(maximumTemperatureDifferenceKelvin,
                         std::abs(static_cast<double>(baselineSample.surfaceTemperatureKelvin) -
                                  static_cast<double>(scrambledSample.surfaceTemperatureKelvin)));
            const glm::vec3 albedoDelta = glm::abs(baselineSample.matteAlbedoRgb - scrambledSample.matteAlbedoRgb);
            maximumAlbedoDifference =
                std::max<double>(maximumAlbedoDifference, std::max({albedoDelta.x, albedoDelta.y, albedoDelta.z}));
        }
    }
    std::printf("  [unified-relief] fault-regime-invariance cells=%u maxHeightDiff=%.9f m maxTempDiff=%.9f K "
                "maxAlbedoDiff=%.9f\n",
                baselineRelief->planetaryCells->grid->totalCellCount, maximumElevationDifferenceMeters,
                maximumTemperatureDifferenceKelvin, maximumAlbedoDifference);
    return maximumElevationDifferenceMeters == 0.0 && maximumTemperatureDifferenceKelvin == 0.0 &&
           maximumAlbedoDifference == 0.0;
}

[[nodiscard]] bool checkContinuousPerturbationLipschitz(const planetRun::Snapshot& evolvedSnapshot) {
    const auto baselineRelief = prepareSurfaceRelief(evolvedSnapshot);
    if (!baselineRelief || !baselineRelief->planetaryCells || !baselineRelief->planetaryCells->grid) {
        return false;
    }
    const auto& cells = *baselineRelief->planetaryCells;
    const auto& grid = *cells.grid;
    const double radiusMeters = cells.referenceRadiusMeters;

    std::uint32_t targetCell = 0U;
    glm::dvec3 targetDirection{0.0, 1.0, 0.0};
    double steepestScore = -1.0;
    for (const auto& edge : grid.edges) {
        const double jump = std::abs(cells.cellElevationsMeters[edge.firstCellIndex] -
                                     cells.cellElevationsMeters[edge.secondCellIndex]);
        const double damage =
            0.5 * (cells.cellPlasticDamages[edge.firstCellIndex] + cells.cellPlasticDamages[edge.secondCellIndex]);
        const double score = jump * (0.2 + damage);
        if (score > steepestScore) {
            steepestScore = score;
            targetCell = edge.firstCellIndex;
            const auto& first = grid.cellDirections[edge.firstCellIndex];
            const auto& second = grid.cellDirections[edge.secondCellIndex];
            targetDirection = glm::normalize(glm::dvec3{first.coordinateX + second.coordinateX,
                                                        first.coordinateY + second.coordinateY,
                                                        first.coordinateZ + second.coordinateZ});
        }
    }

    auto makePerturbedRelief = [&](double elevationDeltaMeters, float damageDelta) {
        auto copy = std::make_shared<PlanetarySurfaceRelief>(cells);
        copy->cellElevationsMeters[targetCell] += elevationDeltaMeters;
        copy->cellColumns[targetCell] = makeSurfaceVoxelColumn(copy->cellElevationsMeters[targetCell]);
        copy->cellPlasticDamages[targetCell] =
            std::clamp(copy->cellPlasticDamages[targetCell] + damageDelta, 0.0f, 1.0f);
        refreshPlanetarySurfaceReliefBounds(*copy);
        SurfaceRelief wrapped{};
        wrapped.planetaryCells = std::move(copy);
        return wrapped;
    };

    // Tile elevations are stored in float32 (1 ULP = 0.244 mm at 3,590 m alpine peaks), so test linear half-scaling
    // well above float32 ULP quantization (+5 mm vs +10 mm) while also checking +1 mm for zero sub-millimeter jump.
    const SurfaceRelief perturbedOneMillimeterElevation = makePerturbedRelief(0.001, 0.0f);
    const SurfaceRelief perturbedHalfElevation = makePerturbedRelief(0.005, 0.0f);
    const SurfaceRelief perturbedElevation = makePerturbedRelief(0.010, 0.0f);
    const SurfaceRelief perturbedDamage = makePerturbedRelief(0.0, 0.001f);

    const glm::dvec3 referenceAxis =
        std::abs(targetDirection.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 tangentEast = glm::normalize(glm::cross(referenceAxis, targetDirection));
    const glm::dvec3 tangentNorth = glm::normalize(glm::cross(targetDirection, tangentEast));

    double maximumOneMillimeterPerturbationMeters = 0.0;
    double maximumHalfElevationPerturbationMeters = 0.0;
    double maximumElevationPerturbationMeters = 0.0;
    double maximumDamagePerturbationMeters = 0.0;
    std::uint32_t baseHint = invalidDelaunayTriangleHint;
    std::uint32_t oneMillimeterHint = invalidDelaunayTriangleHint;
    std::uint32_t halfHeightHint = invalidDelaunayTriangleHint;
    std::uint32_t heightHint = invalidDelaunayTriangleHint;
    std::uint32_t damageHint = invalidDelaunayTriangleHint;
    constexpr int gridSide = 32;
    const regionalCrustCascade::RegionalCascadeSamplingOptions stageAOptions{
        .anchorDistanceMeters = 10'000.0,
        .forceAuthoritativeStageB = false,
    };
    for (int row = 0; row < gridSide; ++row) {
        for (int column = 0; column < gridSide; ++column) {
            const double offsetEastMeters = (static_cast<double>(column) - 15.5) * 4'000.0;
            const double offsetNorthMeters = (static_cast<double>(row) - 15.5) * 4'000.0;
            const glm::dvec3 direction =
                glm::normalize(targetDirection + tangentEast * (offsetEastMeters / radiusMeters) +
                               tangentNorth * (offsetNorthMeters / radiusMeters));
            double baselineHeight = 0.0;
            double oneMillimeterHeight = 0.0;
            double halfPerturbedHeight = 0.0;
            double perturbedHeight = 0.0;
            double damagedHeight = 0.0;
            static_cast<void>(
                sampleSurfaceReliefWithHint(*baselineRelief, direction, baseHint, &baselineHeight, &stageAOptions));
            static_cast<void>(sampleSurfaceReliefWithHint(perturbedOneMillimeterElevation, direction, oneMillimeterHint,
                                                          &oneMillimeterHeight, &stageAOptions));
            static_cast<void>(sampleSurfaceReliefWithHint(perturbedHalfElevation, direction, halfHeightHint,
                                                          &halfPerturbedHeight, &stageAOptions));
            static_cast<void>(sampleSurfaceReliefWithHint(perturbedElevation, direction, heightHint, &perturbedHeight,
                                                          &stageAOptions));
            static_cast<void>(
                sampleSurfaceReliefWithHint(perturbedDamage, direction, damageHint, &damagedHeight, &stageAOptions));
            maximumOneMillimeterPerturbationMeters =
                std::max(maximumOneMillimeterPerturbationMeters, std::abs(oneMillimeterHeight - baselineHeight));
            maximumHalfElevationPerturbationMeters =
                std::max(maximumHalfElevationPerturbationMeters, std::abs(halfPerturbedHeight - baselineHeight));
            maximumElevationPerturbationMeters =
                std::max(maximumElevationPerturbationMeters, std::abs(perturbedHeight - baselineHeight));
            maximumDamagePerturbationMeters =
                std::max(maximumDamagePerturbationMeters, std::abs(damagedHeight - baselineHeight));
        }
    }
    // Also verify Lipschitz continuity through Stage B (16 m) over a local 4 km x 4 km region.
    for (int row = -4; row < 4; ++row) {
        for (int column = -4; column < 4; ++column) {
            const glm::dvec3 direction =
                glm::normalize(targetDirection + tangentEast * ((static_cast<double>(column) * 500.0) / radiusMeters) +
                               tangentNorth * ((static_cast<double>(row) * 500.0) / radiusMeters));
            double baselineHeight = 0.0;
            double oneMillimeterHeight = 0.0;
            double halfPerturbedHeight = 0.0;
            double perturbedHeight = 0.0;
            double damagedHeight = 0.0;
            static_cast<void>(sampleSurfaceReliefWithHint(*baselineRelief, direction, baseHint, &baselineHeight));
            static_cast<void>(sampleSurfaceReliefWithHint(perturbedOneMillimeterElevation, direction, oneMillimeterHint,
                                                          &oneMillimeterHeight));
            static_cast<void>(
                sampleSurfaceReliefWithHint(perturbedHalfElevation, direction, halfHeightHint, &halfPerturbedHeight));
            static_cast<void>(sampleSurfaceReliefWithHint(perturbedElevation, direction, heightHint, &perturbedHeight));
            static_cast<void>(sampleSurfaceReliefWithHint(perturbedDamage, direction, damageHint, &damagedHeight));
            maximumOneMillimeterPerturbationMeters =
                std::max(maximumOneMillimeterPerturbationMeters, std::abs(oneMillimeterHeight - baselineHeight));
            maximumHalfElevationPerturbationMeters =
                std::max(maximumHalfElevationPerturbationMeters, std::abs(halfPerturbedHeight - baselineHeight));
            maximumElevationPerturbationMeters =
                std::max(maximumElevationPerturbationMeters, std::abs(perturbedHeight - baselineHeight));
            maximumDamagePerturbationMeters =
                std::max(maximumDamagePerturbationMeters, std::abs(damagedHeight - baselineHeight));
        }
    }
    std::printf("  [unified-relief] lipschitz +1mm->%.6f m +5mm->%.6f m +10mmHeight->%.6f m +0.001damage->%.6f m\n",
                maximumOneMillimeterPerturbationMeters, maximumHalfElevationPerturbationMeters,
                maximumElevationPerturbationMeters, maximumDamagePerturbationMeters);
    const bool linearHalfScaling =
        maximumHalfElevationPerturbationMeters <= 0.60 * std::max(maximumElevationPerturbationMeters, 1.0e-6);
    return linearHalfScaling && maximumOneMillimeterPerturbationMeters <= 0.010 &&
           maximumElevationPerturbationMeters <= 0.030 && maximumDamagePerturbationMeters <= 10.0;
}

[[nodiscard]] bool checkExactCrossSystemUnification(const planetRun::Snapshot& evolvedSnapshot) {
    const auto relief = prepareSurfaceRelief(evolvedSnapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid) {
        return false;
    }
    const double radiusMeters = evolvedSnapshot.reference.meanSurfaceRadiusMeters;
    const auto& cells = *relief->planetaryCells;
    const auto& grid = *cells.grid;

    glm::dvec3 testDirection = glm::normalize(glm::dvec3{
        grid.cellDirections[0U].coordinateX, grid.cellDirections[0U].coordinateY, grid.cellDirections[0U].coordinateZ});
    double bestJump = -1.0;
    for (const auto& edge : grid.edges) {
        const double jump = std::abs(cells.cellElevationsMeters[edge.firstCellIndex] -
                                     cells.cellElevationsMeters[edge.secondCellIndex]);
        if (jump > bestJump) {
            bestJump = jump;
            const auto& first = grid.cellDirections[edge.firstCellIndex];
            const auto& second = grid.cellDirections[edge.secondCellIndex];
            testDirection = glm::normalize(glm::dvec3{first.coordinateX + second.coordinateX,
                                                      first.coordinateY + second.coordinateY,
                                                      first.coordinateZ + second.coordinateZ});
        }
    }

    const auto explorer = placeSurfaceExplorer(testDirection);
    std::uint32_t rendererHint = invalidDelaunayTriangleHint;
    double continuousRendererElevation = 0.0;
    static_cast<void>(sampleSurfaceReliefWithHint(*relief, testDirection, rendererHint, &continuousRendererElevation));
    const double explorerElevation = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief.get());

    const auto unifiedSampler = UnifiedAuthoritativeElevationSampler::create(evolvedSnapshot);
    std::uint32_t hint = invalidDelaunayTriangleHint;
    const double fluidBedElevation = unifiedSampler.sampleElevationMeters(testDirection, hint);

    const jolt::JoltLibrary joltLibrary{};
    const auto collisionShape = buildSurfaceCollisionTile(explorer, relief.get(), radiusMeters, glm::ivec2{0, 0});
    if (!collisionShape) {
        return false;
    }
    const glm::dvec2 cellCenter = readSurfaceVoxelCellCenterMeters({0, 0});
    const double cellCenterX = cellCenter.x;
    const double cellCenterZ = cellCenter.y;
    const glm::dvec3 cellCenterDirection = glm::normalize(
        surfaceDirectionToWorld(explorer, {cellCenterX / radiusMeters, 1.0, cellCenterZ / radiusMeters}));
    std::uint32_t cellHint = invalidDelaunayTriangleHint;
    const double expectedVoxelTopMeters =
        surfaceVoxelColumnElevationMeters(sampleSurfaceReliefWithHint(*relief, cellCenterDirection, cellHint).column);

    const float rayStartY = static_cast<float>(expectedVoxelTopMeters + 50.0);
    const JPH::RayCast ray{JPH::Vec3{static_cast<float>(cellCenterX), rayStartY, static_cast<float>(cellCenterZ)},
                           JPH::Vec3{0.0f, -100.0f, 0.0f}};
    JPH::RayCastResult hit{};
    const bool hitTerrain = collisionShape->CastRay(ray, JPH::SubShapeIDCreator{}, hit);
    const double joltTopMeters =
        hitTerrain ? (static_cast<double>(rayStartY) - 100.0 * static_cast<double>(hit.mFraction)) : 0.0;

    const auto clock = evolvedSnapshot.sample->time.elapsedSeconds.toSimulationClock();
    LocalSurfaceFlowPatch flowPatch{};
    initializeLocalSurfaceFlowPatch(flowPatch, evolvedSnapshot, testDirection, clock);
    const auto reliefWithFlow = attachLocalSurfaceFlowSnapshot(relief, flowPatch.snapshot);
    const double landingElevationWithFlow =
        readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, reliefWithFlow.get());

    const double explorerDifferenceMeters = std::abs(explorerElevation - expectedVoxelTopMeters);
    const double fluidBedDifferenceMeters = std::abs(fluidBedElevation - continuousRendererElevation);
    const double joltDifferenceMeters = std::abs(joltTopMeters - expectedVoxelTopMeters);
    const double dryLandingDifferenceMeters = std::abs(landingElevationWithFlow - explorerElevation);
    std::printf("  [unified-relief] unification explorerDifference=%.9f m fluidBedDifference=%.9f m "
                "joltDifference=%.6f m dryLandingDifference=%.9f m\n",
                explorerDifferenceMeters, fluidBedDifferenceMeters, joltDifferenceMeters, dryLandingDifferenceMeters);
    return hitTerrain && explorerDifferenceMeters == 0.0 && fluidBedDifferenceMeters == 0.0 &&
           joltDifferenceMeters < 1.0e-3 && dryLandingDifferenceMeters == 0.0;
}

[[nodiscard]] bool checkSixRockOpticalAndStratigraphyBands() {
    const auto lookup = buildSpeciesOpticalLookup(simulation::thermodynamics::defaultComponentLaws());
    const glm::vec3 felsicAlbedo =
        readSpeciesMatteAlbedoRgb(lookup, static_cast<std::uint8_t>(simulation::thermodynamics::felsicComponent));
    const glm::vec3 basaltAlbedo =
        readSpeciesMatteAlbedoRgb(lookup, static_cast<std::uint8_t>(simulation::thermodynamics::basaltComponent));
    const glm::vec3 sulfurAlbedo =
        readSpeciesMatteAlbedoRgb(lookup, static_cast<std::uint8_t>(simulation::thermodynamics::sulfurComponent));
    const glm::vec3 peridotiteAlbedo =
        readSpeciesMatteAlbedoRgb(lookup, static_cast<std::uint8_t>(simulation::thermodynamics::forsteriteComponent));

    // Confirm zero [0.025, 0.35] ceiling: felsic granite and sulfur exceed 0.42 in linear optical albedo.
    const bool albedosUncapped = felsicAlbedo.r > 0.42f && sulfurAlbedo.r > 0.45f && basaltAlbedo.r < 0.12f;

    const std::array<float, 3U> thicknesses{250.0f, 250.0f, 250.0f};
    const std::array<glm::vec3, surfaceStratigraphyLayerCount> bands{
        basaltAlbedo,
        sulfurAlbedo,
        felsicAlbedo,
        peridotiteAlbedo,
    };

    const glm::vec3 capBand = evaluateStratigraphicAlbedoAtExhumationDepth(thicknesses, bands, 0.0);
    const glm::vec3 sulfurBand = evaluateStratigraphicAlbedoAtExhumationDepth(thicknesses, bands, 260.0);
    const glm::vec3 felsicBand = evaluateStratigraphicAlbedoAtExhumationDepth(thicknesses, bands, 520.0);
    const glm::vec3 basementBand = evaluateStratigraphicAlbedoAtExhumationDepth(thicknesses, bands, 800.0);

    const bool bandsDistinct =
        glm::length(capBand - basaltAlbedo) < 1.0e-3f && glm::length(sulfurBand - sulfurAlbedo) < 1.0e-2f &&
        glm::length(felsicBand - felsicAlbedo) < 1.0e-3f && glm::length(basementBand - peridotiteAlbedo) < 1.0e-4f;
    std::printf("  [unified-relief] 6-rock optical felsicR=%.3f sulfurR=%.3f basaltR=%.3f strataDistinct=%s\n",
                felsicAlbedo.r, sulfurAlbedo.r, basaltAlbedo.r, bandsDistinct ? "yes" : "no");
    return albedosUncapped && bandsDistinct;
}

[[nodiscard]] bool checkCornerTileAmbientSkinTemperatureContinuity(const planetRun::Snapshot& moltenSnapshot) {
    PersistentSurfaceFlowStore store{};
    const auto& grid = *moltenSnapshot.sample->matter->grid;
    const auto& direction = grid.cellDirections.front();
    const glm::dvec3 site =
        glm::normalize(glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ});
    auto selected = selectOrAcquirePersistentSurfaceFlowTile(store, moltenSnapshot, site, 0.0, true, nullptr);
    if (!selected || *selected == nullptr) {
        return false;
    }
    const auto clock = moltenSnapshot.sample->time.elapsedSeconds.toSimulationClock();
    auto stepped = stepActivePersistentSurfaceFlowTile(store, clock, 2.0, nullptr);
    if (!stepped) {
        return false;
    }
    const auto* active = activePersistentSurfaceFlowTile(store);
    if (active == nullptr || !active->snapshot) {
        return false;
    }
    const auto& snapshot = *active->snapshot;
    if (!(snapshot.ambientSkinTemperatureKelvin > 0.0) || snapshot.temperatureKelvin.empty()) {
        return false;
    }
    const std::size_t gridSide = snapshot.gridSideCells;
    const std::array<std::size_t, 4U> corners{
        0U,
        gridSide - 1U,
        (gridSide - 1U) * gridSide,
        gridSide * gridSide - 1U,
    };
    double maximumCornerDeviationKelvin = 0.0;
    for (const std::size_t cornerIndex : corners) {
        maximumCornerDeviationKelvin = std::max(maximumCornerDeviationKelvin,
                                                std::abs(static_cast<double>(snapshot.temperatureKelvin[cornerIndex]) -
                                                         snapshot.ambientSkinTemperatureKelvin));
    }
    std::printf("  [unified-relief] corner-tile ambientSkin=%.1f K maxCornerDeviation=%.3f K\n",
                snapshot.ambientSkinTemperatureKelvin, maximumCornerDeviationKelvin);
    return std::isfinite(snapshot.ambientSkinTemperatureKelvin) && maximumCornerDeviationKelvin < 250.0;
}

[[nodiscard]] bool checkPartiallyMoltenFortyFourPercentAmbientContinuity(const planetRun::Snapshot& moltenSnapshot) {
    // Regression for live 44%-melt hopping dark-circle bug (41.09S 154.21W: T_bulk ~ 1780 K, T_static_skin = 1523 K,
    // solidus = 1475.2 K, liquidus = 2047.6 K, liquidMassFraction = 0.444).
    constexpr double staticInitialSkinKelvin = 1523.0;
    constexpr double bulkTemperatureKelvin = 1780.0;
    constexpr double solidusKelvin = 1475.2;
    constexpr double liquidusKelvin = 2047.6;
    constexpr double mobileDepthMeters = 19'392.7;
    constexpr double canonicalSubstepSeconds = defaultLocalFlowMaximumSubstepSeconds;

    simulation::surfaceFlow::SurfaceFlowCellState cell{};
    cell.bedElevationMeters = -mobileDepthMeters;
    cell.mobileDepthMeters = mobileDepthMeters;
    cell.temperatureKelvin = bulkTemperatureKelvin;
    cell.liquidMassFraction = 0.444;
    cell.densityKilogramsPerCubicMeter = 2850.0;
    cell.specificHeatCapacityJoulesPerKilogramKelvin = 1200.0;
    cell.thermalConductivityWattsPerMeterKelvin = 4.0;
    cell.latentHeatOfFusionJoulesPerKilogram = 4.0e5;
    cell.solidusTemperatureKelvin = solidusKelvin;
    cell.liquidusTemperatureKelvin = liquidusKelvin;
    cell.meltPercolationThreshold = 0.40;
    cell.surfaceEmissivity = 0.92;
    cell.surfaceAlbedo = 0.08;
    cell.solarIrradianceWattsPerSquareMeter = 340.0;
    cell.substrateConductanceWattsPerSquareMeterKelvin = 0.25;
    cell.substrateTemperatureKelvin = bulkTemperatureKelvin;

    LocalSurfaceFlowPatch patch{};
    patch.hasActiveMobileFlow = true;
    patch.gridSideCells = 2U;
    patch.cellSpacingMeters = defaultLocalFlowCellSpacingMeters;
    patch.planetRadiusMeters = 6.371e6;
    patch.enableAstronomicalForcing = false;
    patch.solverConfiguration.spaceTemperatureKelvin = 2.725;
    patch.solverConfiguration.enablePhaseExchange = false;
    patch.state.cells.assign(4U, cell);
    patch.cellBaseElevationsMeters.assign(4U, 0.0);
    patch.cellSkinTemperaturesKelvin.assign(4U, staticInitialSkinKelvin);
    patch.cellIronFractions.assign(4U, 0.11f);
    patch.quiescentAmbientReference = buildQuiescentAmbientOceanReference(patch);
    if (!patch.quiescentAmbientReference.valid ||
        std::abs(patch.quiescentAmbientReference.referenceInitialSkinTemperatureKelvin - staticInitialSkinKelvin) >
            1.0e-6) {
        std::fprintf(stderr, "[unified-relief] 44%%-melt ambient reference failed to initialize from static skin.\n");
        return false;
    }

    // Mirror exact PlanetSurface.vert.slang resolveSurfaceEmissionRadiance shader ambient scaling formula.
    const auto evaluateShaderAmbientTemperature = [](const LocalSurfaceFlowSnapshot& snapshot,
                                                     float staticChunkTemperatureKelvin) noexcept -> float {
        const float referenceKelvin = static_cast<float>(resolveAmbientMoltenSkinReferenceTemperatureKelvin(snapshot));
        const float ambientSkinKelvin = static_cast<float>(snapshot.ambientSkinTemperatureKelvin);
        double meltGateStartKelvin = 0.0;
        double meltGateEndKelvin = 0.0;
        computeAmbientMoltenSkinGateKelvin(snapshot, meltGateStartKelvin, meltGateEndKelvin);
        const float gateStart = static_cast<float>(meltGateStartKelvin);
        const float gateEnd = static_cast<float>(meltGateEndKelvin);
        if (referenceKelvin > 1.0f && ambientSkinKelvin > 1.0f && ambientSkinKelvin < referenceKelvin &&
            gateEnd > gateStart && staticChunkTemperatureKelvin > gateStart) {
            const float meltSpan = std::max(1.0f, gateEnd - gateStart);
            const float meltProgress = std::clamp((staticChunkTemperatureKelvin - gateStart) / meltSpan, 0.0f, 1.0f);
            const float meltWeight = meltProgress * meltProgress * (3.0f - 2.0f * meltProgress);
            const float cooledScale = std::clamp(ambientSkinKelvin / referenceKelvin, 0.15f, 1.0f);
            return staticChunkTemperatureKelvin * (1.0f + (cooledScale - 1.0f) * meltWeight);
        }
        return staticChunkTemperatureKelvin;
    };

    constexpr std::array<double, 4U> checkpointSeconds{0.0, 22.0, 47.0, 120.0};
    constexpr std::array<float, 5U> coldSolidRockKelvin{260.0f, 700.0f, 1100.0f, 1200.0f, 1400.0f};
    std::array<double, 4U> observedBoundarySkinKelvin{};
    double maximumBoundaryDeviationKelvin = 0.0;
    double maximumShaderParityDeviationKelvin = 0.0;
    double maximumColdRockChangeKelvin = 0.0;

    simulation::surfaceFlow::SurfaceFlowCellState boundaryCell = cell;
    double boundarySkinTemperatureKelvin = staticInitialSkinKelvin;
    std::uint64_t currentSubstep = 0U;
    for (std::size_t checkpointIndex = 0U; checkpointIndex < checkpointSeconds.size(); ++checkpointIndex) {
        const std::uint64_t targetSubstep =
            static_cast<std::uint64_t>(std::llround(checkpointSeconds[checkpointIndex] / canonicalSubstepSeconds));
        while (currentSubstep < targetSubstep) {
            const double skinThickness = computeRadiativeSkinThicknessMetersInline(boundaryCell.mobileDepthMeters);
            const double skinMass = boundaryCell.densityKilogramsPerCubicMeter * skinThickness;
            const double carriedSkinAnomalyJoules =
                skinMass * (computeCellSpecificInternalEnergyInline(boundaryCell, boundarySkinTemperatureKelvin) -
                            computeCellSpecificInternalEnergyInline(boundaryCell, boundaryCell.temperatureKelvin));
            (void)advanceSingleCellRadiativeSurfaceSkin(boundaryCell, boundarySkinTemperatureKelvin, 1.0,
                                                        carriedSkinAnomalyJoules, 0.0, canonicalSubstepSeconds,
                                                        patch.solverConfiguration);
            ++currentSubstep;
        }
        patch.completedCanonicalSubsteps = currentSubstep;
        patch.localElapsedSeconds = static_cast<double>(currentSubstep) * canonicalSubstepSeconds;
        patch.state.cells.assign(4U, boundaryCell);
        patch.cellSkinTemperaturesKelvin.assign(4U, boundarySkinTemperatureKelvin);
        const auto snapshot = publishLocalSurfaceFlowSnapshot(patch);
        if (!snapshot) {
            return false;
        }

        const float hostAmbientKelvin =
            evaluateAmbientQuiescentSkinTemperatureKelvin(*snapshot, static_cast<float>(staticInitialSkinKelvin));
        const float shaderAmbientKelvin =
            evaluateShaderAmbientTemperature(*snapshot, static_cast<float>(staticInitialSkinKelvin));
        const double boundaryDeviation =
            std::abs(static_cast<double>(hostAmbientKelvin) - boundarySkinTemperatureKelvin);
        const double shaderParityDeviation = std::abs(static_cast<double>(shaderAmbientKelvin - hostAmbientKelvin));
        observedBoundarySkinKelvin[checkpointIndex] = boundarySkinTemperatureKelvin;
        maximumBoundaryDeviationKelvin = std::max(maximumBoundaryDeviationKelvin, boundaryDeviation);
        maximumShaderParityDeviationKelvin = std::max(maximumShaderParityDeviationKelvin, shaderParityDeviation);

        for (const float rockTemperature : coldSolidRockKelvin) {
            const float hostRock = evaluateAmbientQuiescentSkinTemperatureKelvin(*snapshot, rockTemperature);
            const float shaderRock = evaluateShaderAmbientTemperature(*snapshot, rockTemperature);
            maximumColdRockChangeKelvin =
                std::max({maximumColdRockChangeKelvin, std::abs(static_cast<double>(hostRock - rockTemperature)),
                          std::abs(static_cast<double>(shaderRock - rockTemperature))});
        }
    }

    const bool cooledMonotonically = observedBoundarySkinKelvin[0U] == staticInitialSkinKelvin &&
                                     observedBoundarySkinKelvin[1U] < observedBoundarySkinKelvin[0U] - 10.0 &&
                                     observedBoundarySkinKelvin[2U] < observedBoundarySkinKelvin[1U] - 10.0 &&
                                     observedBoundarySkinKelvin[3U] < observedBoundarySkinKelvin[2U] - 20.0;

    // Verify zero spawn step and 128 m tile-hop continuity on an authoritative molten planet snapshot.
    const auto relief = prepareSurfaceRelief(moltenSnapshot);
    if (!relief) {
        return false;
    }
    const auto& grid = *moltenSnapshot.sample->matter->grid;
    const glm::dvec3 site =
        glm::normalize(glm::dvec3{grid.cellDirections.front().coordinateX, grid.cellDirections.front().coordinateY,
                                  grid.cellDirections.front().coordinateZ});
    core::WorkQueue workQueue(4U);
    PersistentSurfaceFlowStore store{};
    auto firstTile = selectOrAcquirePersistentSurfaceFlowTile(store, moltenSnapshot, site, 0.0, true, &workQueue);
    if (!firstTile || *firstTile == nullptr || !(*firstTile)->snapshot) {
        return false;
    }
    std::uint32_t hint = invalidDelaunayTriangleHint;
    const auto reliefAtCenter = sampleSurfaceReliefWithHint(*relief, (*firstTile)->centerDirectionUnit, hint);
    const std::size_t centerCell =
        static_cast<std::size_t>((*firstTile)->gridSideCells / 2U) * (*firstTile)->gridSideCells +
        ((*firstTile)->gridSideCells / 2U);
    const double initialSpawnDifferenceKelvin = std::abs((*firstTile)->cellSkinTemperaturesKelvin[centerCell] -
                                                         static_cast<double>(reliefAtCenter.surfaceTemperatureKelvin));

    const auto clock = moltenSnapshot.sample->time.elapsedSeconds.toSimulationClock();
    if (!stepActivePersistentSurfaceFlowTile(store, clock, 1.0, &workQueue)) {
        return false;
    }
    const double tileStrideRadians =
        (static_cast<double>(defaultLocalFlowGridSideCells) * defaultLocalFlowCellSpacingMeters) /
        std::max(moltenSnapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const glm::dvec3 hoppedSite = glm::normalize(site + (*firstTile)->eastAxisUnit * tileStrideRadians);
    auto hoppedTile = selectOrAcquirePersistentSurfaceFlowTile(store, moltenSnapshot, hoppedSite,
                                                               store.sessionElapsedSeconds, true, &workQueue);
    if (!hoppedTile || *hoppedTile == nullptr || !(*hoppedTile)->snapshot) {
        return false;
    }
    const auto hoppedRelief = sampleSurfaceReliefWithHint(*relief, (*hoppedTile)->centerDirectionUnit, hint);
    const float hoppedAmbientKelvin =
        evaluateAmbientQuiescentSkinTemperatureKelvin(*(*hoppedTile)->snapshot, hoppedRelief.surfaceTemperatureKelvin);
    const double hoppedCenterDifferenceKelvin =
        std::abs((*hoppedTile)->cellSkinTemperaturesKelvin[centerCell] - static_cast<double>(hoppedAmbientKelvin));

    std::printf("  [unified-relief] 44%%-melt ambient continuity T(0/22/47/120s)=(%.1f/%.1f/%.1f/%.1f K) "
                "max|amb-edge|=%.4f K shaderParity=%.4f K coldRockDiff=%.6f K spawnDiff=%.3f K hop128mDiff=%.3f K\n",
                observedBoundarySkinKelvin[0U], observedBoundarySkinKelvin[1U], observedBoundarySkinKelvin[2U],
                observedBoundarySkinKelvin[3U], maximumBoundaryDeviationKelvin, maximumShaderParityDeviationKelvin,
                maximumColdRockChangeKelvin, initialSpawnDifferenceKelvin, hoppedCenterDifferenceKelvin);
    return cooledMonotonically && maximumBoundaryDeviationKelvin < 2.0 && maximumShaderParityDeviationKelvin < 0.05 &&
           maximumColdRockChangeKelvin == 0.0 && initialSpawnDifferenceKelvin < 2.0 &&
           hoppedCenterDifferenceKelvin < 2.0;
}

[[nodiscard]] bool checkDiagnosticMapLayers(const planetRun::Snapshot& evolvedSnapshot) {
    const auto extracted = acquireAuthoritativeCrustalReliefData(evolvedSnapshot);
    if (!extracted || !extracted->surfaceGrid || !extracted->crustalSurface) {
        return false;
    }
    const std::uint32_t cellCount = extracted->surfaceGrid->totalCellCount;
    const auto elevationLayer = buildElevationDiagnosticLayer(extracted->cellElevationsMeters);
    const auto motionLayer = buildCrustalMotionDiagnosticLayer(extracted->crustalSurface.get(), cellCount);
    const auto strainLayer = buildCrustalStrainDiagnosticLayer(extracted->crustalSurface.get(), cellCount);

    const auto layerIsFiniteAndSized = [&](const DiagnosticSurfaceLayerData& layer) noexcept {
        if (layer.colorsAndScalars.size() != cellCount || !std::isfinite(layer.minimumValue) ||
            !std::isfinite(layer.maximumValue) || layer.label.empty()) {
            return false;
        }
        for (const glm::vec3& swatch : layer.legendSwatchColors) {
            if (!std::isfinite(swatch.r) || !std::isfinite(swatch.g) || !std::isfinite(swatch.b)) {
                return false;
            }
        }
        for (const glm::vec4& entry : layer.colorsAndScalars) {
            if (!std::isfinite(entry.x) || !std::isfinite(entry.y) || !std::isfinite(entry.z) ||
                !std::isfinite(entry.w)) {
                return false;
            }
        }
        return true;
    };

    // Synthetic motion azimuth & strain contrast verification on a 4-cell crustal state.
    simulation::crustalSurface::CrustalSurfaceState syntheticCrustal{};
    syntheticCrustal.cellCount = 4U;
    syntheticCrustal.plateVelocityEastMetersPerSecond = {0.0f, 1.0e-9f, 0.0f, -1.0e-9f};
    syntheticCrustal.plateVelocityNorthMetersPerSecond = {0.0f, 0.0f, 1.0e-9f, 0.0f};
    syntheticCrustal.strainRateInvariantPerSecond = {0.0f, 1.0e-18f, 1.0e-15f, 1.0e-13f};
    syntheticCrustal.plasticDamage = {0.0f, 0.05f, 0.45f, 0.92f};

    const auto syntheticMotion = buildCrustalMotionDiagnosticLayer(&syntheticCrustal, 4U);
    const auto syntheticStrain = buildCrustalStrainDiagnosticLayer(&syntheticCrustal, 4U);
    const float eastNorthHueDistance =
        glm::length(glm::vec3(syntheticMotion.colorsAndScalars[1U]) - glm::vec3(syntheticMotion.colorsAndScalars[2U]));
    const float staticVsActiveMotionContrast =
        glm::length(glm::vec3(syntheticMotion.colorsAndScalars[1U]) - glm::vec3(syntheticMotion.colorsAndScalars[0U]));
    const float rigidStrainBrightness = syntheticStrain.colorsAndScalars[0U].r +
                                        syntheticStrain.colorsAndScalars[0U].g + syntheticStrain.colorsAndScalars[0U].b;
    const float faultStrainBrightness = syntheticStrain.colorsAndScalars[3U].r +
                                        syntheticStrain.colorsAndScalars[3U].g + syntheticStrain.colorsAndScalars[3U].b;

    const bool allFinite = layerIsFiniteAndSized(elevationLayer) && layerIsFiniteAndSized(motionLayer) &&
                           layerIsFiniteAndSized(strainLayer);
    const bool elevationHasRelief = (elevationLayer.maximumValue - elevationLayer.minimumValue) > 10.0;
    const bool motionSignaturesValid = syntheticMotion.colorsAndScalars[0U].w == 0.0f &&
                                       syntheticMotion.colorsAndScalars[1U].w > 2.5f && eastNorthHueDistance > 0.25f &&
                                       staticVsActiveMotionContrast > 0.25f;
    const bool strainSignaturesValid = rigidStrainBrightness < 0.30f && faultStrainBrightness > 2.0f &&
                                       syntheticStrain.colorsAndScalars[3U].w > syntheticStrain.colorsAndScalars[1U].w;

    std::printf("  [unified-relief] map-layers finite=%d elev=[%.0f, %.0f] m motionMax=%.2f cm/yr "
                "strain=[%.2f, %.2f] log10(1/s) hueDiff=%.3f faultGlow=%.2f\n",
                allFinite ? 1 : 0, elevationLayer.minimumValue, elevationLayer.maximumValue, motionLayer.maximumValue,
                strainLayer.minimumValue, strainLayer.maximumValue, eastNorthHueDistance, faultStrainBrightness);
    return allFinite && elevationHasRelief && motionSignaturesValid && strainSignaturesValid;
}

[[nodiscard]] bool checkStageCOverhangPropagationAndJoltWalkUnderParity(const planetRun::Snapshot& evolvedSnapshot) {
    // 1. Verify PrepareSurfaceRelief enables hasSurfaceGaps whenever regional cascade is active.
    const auto evolvedRelief = prepareSurfaceRelief(evolvedSnapshot);
    if (!evolvedRelief || !evolvedRelief->planetaryCells || !evolvedRelief->planetaryCells->hasSurfaceGaps) {
        return false;
    }

    // 2. Verify UnifiedCrustalPointEvaluation -> buildPlanetaryMaterialSample quantizes floorLayer/ceilingLayer and
    //    clamps roof slab thickness >= 4 layers (1.0 m) cleanly.
    const auto& planetary = *evolvedRelief->planetaryCells;
    regionalCrustCascade::RegionalCrustTileSample syntheticGapSample{};
    syntheticGapSample.valid = true;
    syntheticGapSample.elevationMeters = 102.0;
    syntheticGapSample.hasOverhangGap = true;
    syntheticGapSample.overhangFloorElevationMeters = 100.0f;
    syntheticGapSample.overhangCeilingElevationMeters = 102.75f;
    syntheticGapSample.overhangRoofElevationMeters = 104.25f;
    const std::array<double, 3U> uniformWeights{1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0};
    const std::array<double, 3U> horizons{104.0, 104.0, 104.0};
    const std::array<CellStratigraphySummary, 3U> stratigraphy{};
    const auto evaluatedGap = evaluateUnifiedCrustalSurfacePointFromCascade(
        syntheticGapSample, 102.0, horizons, stratigraphy, uniformWeights, false, 280.0f, defaultMatteSurfaceAlbedoRgb);
    const auto materialSample = buildPlanetaryMaterialSample(planetary, evaluatedGap, 0U, 0U);
    const bool propagationValid = evaluatedGap.hasOverhangGap && hasSurfaceGap(materialSample.column) &&
                                  materialSample.column.floorLayer == makeSurfaceVoxelColumn(100.0).topLayer &&
                                  materialSample.column.ceilingLayer == makeSurfaceVoxelColumn(102.75).topLayer &&
                                  (materialSample.column.topLayer - materialSample.column.ceilingLayer) >= 4;

    // 3. Verify Jolt collision & SurfaceExplorer walk-under clearance + ceiling blocking on a real 2.75 m overhang.
    constexpr double radiusMeters = 6.371e6;
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    if (!grid || grid->totalCellCount == 0U) {
        return false;
    }
    const std::uint32_t outsideCell = 0U;
    const std::uint32_t overhangCell = grid->cellNeighborIndices[outsideCell][0U];
    std::vector<double> elevations(grid->totalCellCount, 100.0);
    PlanetarySurfaceRelief testPlanetary = buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, {}, {}, false);
    testPlanetary.cellColumns[outsideCell] = makeSurfaceVoxelColumn(100.0);
    testPlanetary.cellColumns[overhangCell] = materialSample.column;
    refreshPlanetarySurfaceReliefBounds(testPlanetary);
    const SurfaceRelief overhangRelief{
        .reference = {},
        .planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(std::move(testPlanetary)),
        .revision = 1U,
    };

    const auto& overhangDirectionRaw = grid->cellDirections[overhangCell];
    const glm::dvec3 overhangDirection = glm::normalize(glm::dvec3{
        overhangDirectionRaw.coordinateX, overhangDirectionRaw.coordinateY, overhangDirectionRaw.coordinateZ});
    SurfaceExplorer explorer = placeSurfaceExplorer(overhangDirection);
    const jolt::JoltLibrary joltLibrary{};
    const auto collisionShape = buildSurfaceCollisionTile(explorer, &overhangRelief, radiusMeters, glm::ivec2{0, 0});
    if (!collisionShape) {
        return false;
    }

    const glm::dvec2 cellCenter = readSurfaceVoxelCellCenterMeters({0, 0});
    const double expectedFloorMeters = materialSample.column.floorLayer * surfaceVoxelHeightMeters;
    const double expectedCeilingMeters = materialSample.column.ceilingLayer * surfaceVoxelHeightMeters;
    const double expectedTopMeters = materialSample.column.topLayer * surfaceVoxelHeightMeters;

    const auto castVerticalRay = [&](float startY, float deltaY, double& hitYOut) noexcept -> bool {
        const JPH::RayCast ray{JPH::Vec3{static_cast<float>(cellCenter.x), startY, static_cast<float>(cellCenter.y)},
                               JPH::Vec3{0.0f, deltaY, 0.0f}};
        JPH::RayCastResult hit{};
        if (!collisionShape->CastRay(ray, JPH::SubShapeIDCreator{}, hit)) {
            return false;
        }
        hitYOut = static_cast<double>(startY) + static_cast<double>(deltaY) * static_cast<double>(hit.mFraction);
        return true;
    };

    double joltRoofHitMeters = 0.0;
    double joltFloorHitMeters = 0.0;
    double joltCeilingHitMeters = 0.0;
    const bool hitRoof = castVerticalRay(static_cast<float>(expectedTopMeters + 10.0), -20.0f, joltRoofHitMeters);
    const bool hitFloor = castVerticalRay(static_cast<float>(expectedFloorMeters + 1.0), -4.0f, joltFloorHitMeters);
    const bool hitCeiling = castVerticalRay(static_cast<float>(expectedFloorMeters + 1.0), +6.0f, joltCeilingHitMeters);

    const bool walkUnderFits = fitsSurfaceFootprint(explorer, radiusMeters, overhangRelief, expectedFloorMeters);
    applySurfaceContact(explorer, radiusMeters, &overhangRelief, expectedFloorMeters, true);
    const bool explorerInsideGap = explorer.insideSurfaceGap;
    const double explorerUnderGroundMeters =
        readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &overhangRelief);
    const double blockedHeadFeetMeters =
        fitSurfaceFootprintMeters(explorer, radiusMeters, overhangRelief, expectedCeilingMeters - 0.5);
    const bool headBlockedBelowCeiling =
        blockedHeadFeetMeters <= expectedCeilingMeters - surfacePlayerClearanceMeters + 1.0e-3;

    const double roofError = std::abs(joltRoofHitMeters - expectedTopMeters);
    const double floorError = std::abs(joltFloorHitMeters - expectedFloorMeters);
    const double ceilingError = std::abs(joltCeilingHitMeters - expectedCeilingMeters);
    std::printf("  [unified-relief] 3d-overhang-parity hasGaps=%d prop=%d jolt(roofErr=%.5f floorErr=%.5f "
                "ceilErr=%.5f) walkUnder=%d insideGap=%d underGroundErr=%.6f headBlocked=%d\n",
                evolvedRelief->planetaryCells->hasSurfaceGaps ? 1 : 0, propagationValid ? 1 : 0, roofError, floorError,
                ceilingError, walkUnderFits ? 1 : 0, explorerInsideGap ? 1 : 0,
                std::abs(explorerUnderGroundMeters - expectedFloorMeters), headBlockedBelowCeiling ? 1 : 0);
    return propagationValid && hitRoof && hitFloor && hitCeiling && roofError < 1.0e-3 && floorError < 1.0e-3 &&
           ceilingError < 1.0e-3 && walkUnderFits && explorerInsideGap &&
           std::abs(explorerUnderGroundMeters - expectedFloorMeters) < 1.0e-6 && headBlockedBelowCeiling;
}

} // namespace

bool checkUnifiedSurfaceRelief() {
    const bool smoothSphere = checkUniformSmoothSphereZeroRelief();
    const bool sixRockOptical = checkSixRockOpticalAndStratigraphyBands();
    const auto evolved15Myr = acquireSharedSeed42EvolvedSnapshot();
    const auto evolved1Myr = buildEvolvedSnapshot(42U, 3U, 1U);
    const auto moltenYear0 = buildEvolvedSnapshot(42U, 3U, 0U);
    if (!evolved15Myr || !evolved1Myr || !moltenYear0) {
        std::fprintf(stderr, "[unified-relief] Failed building planet snapshots.\n");
        return false;
    }
    const bool mapLayersValid = checkDiagnosticMapLayers(*evolved15Myr);
    const bool stageDiagnosticsValid = checkStageDiagnosticLayersAndVectorOverlays(*evolved15Myr);
    const bool faultRegimeInvariant = checkFaultRegimeAndMorphologyInvariance(*evolved15Myr);
    const bool lipschitzContinuous = checkContinuousPerturbationLipschitz(*evolved15Myr);
    const bool unified15Myr = checkExactCrossSystemUnification(*evolved15Myr);
    const bool unified1Myr = checkExactCrossSystemUnification(*evolved1Myr);
    const bool cornerContinuity = checkCornerTileAmbientSkinTemperatureContinuity(*moltenYear0);
    const bool partiallyMoltenAmbientContinuity = checkPartiallyMoltenFortyFourPercentAmbientContinuity(*moltenYear0);
    const bool overhangParity = checkStageCOverhangPropagationAndJoltWalkUnderParity(*evolved15Myr);
    return smoothSphere && sixRockOptical && mapLayersValid && stageDiagnosticsValid && faultRegimeInvariant &&
           lipschitzContinuous && unified15Myr && unified1Myr && cornerContinuity && partiallyMoltenAmbientContinuity &&
           overhangParity;
}

bool checkStageDiagnosticLayersAndVectorsSuite() {
    const auto evolved15Myr = acquireSharedSeed42EvolvedSnapshot();
    if (!evolved15Myr) {
        std::fprintf(stderr, "[stage-diagnostics] Failed building evolved snapshot.\n");
        return false;
    }
    return checkDiagnosticMapLayers(*evolved15Myr) && checkStageDiagnosticLayersAndVectorOverlays(*evolved15Myr);
}

} // namespace derivean::engine::test
