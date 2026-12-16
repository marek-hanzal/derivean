#include "surface-relief/UnifiedSurfaceReliefTests.hpp"

#include "jolt/service/JoltLibrary.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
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
            scrambledMemory->columns[columnIndex].volcanicVentTemperatureKelvin = 1'750.0;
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

    const SurfaceRelief perturbedElevation = makePerturbedRelief(0.001, 0.0f);
    const SurfaceRelief perturbedDamage = makePerturbedRelief(0.0, 0.001f);

    const glm::dvec3 referenceAxis =
        std::abs(targetDirection.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 tangentEast = glm::normalize(glm::cross(referenceAxis, targetDirection));
    const glm::dvec3 tangentNorth = glm::normalize(glm::cross(targetDirection, tangentEast));

    double maximumElevationPerturbationMeters = 0.0;
    double maximumDamagePerturbationMeters = 0.0;
    std::uint32_t baseHint = invalidDelaunayTriangleHint;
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
            double perturbedHeight = 0.0;
            double damagedHeight = 0.0;
            static_cast<void>(
                sampleSurfaceReliefWithHint(*baselineRelief, direction, baseHint, &baselineHeight, &stageAOptions));
            static_cast<void>(sampleSurfaceReliefWithHint(perturbedElevation, direction, heightHint, &perturbedHeight,
                                                          &stageAOptions));
            static_cast<void>(
                sampleSurfaceReliefWithHint(perturbedDamage, direction, damageHint, &damagedHeight, &stageAOptions));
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
            double perturbedHeight = 0.0;
            double damagedHeight = 0.0;
            static_cast<void>(sampleSurfaceReliefWithHint(*baselineRelief, direction, baseHint, &baselineHeight));
            static_cast<void>(sampleSurfaceReliefWithHint(perturbedElevation, direction, heightHint, &perturbedHeight));
            static_cast<void>(sampleSurfaceReliefWithHint(perturbedDamage, direction, damageHint, &damagedHeight));
            maximumElevationPerturbationMeters =
                std::max(maximumElevationPerturbationMeters, std::abs(perturbedHeight - baselineHeight));
            maximumDamagePerturbationMeters =
                std::max(maximumDamagePerturbationMeters, std::abs(damagedHeight - baselineHeight));
        }
    }
    std::printf("  [unified-relief] lipschitz +1mmHeight->%.6f m +0.001damage->%.6f m\n",
                maximumElevationPerturbationMeters, maximumDamagePerturbationMeters);
    return maximumElevationPerturbationMeters <= 0.015 && maximumDamagePerturbationMeters <= 10.0;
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
    const auto rendererSample =
        sampleSurfaceReliefWithHint(*relief, testDirection, rendererHint, &continuousRendererElevation);
    const double quantizedRendererElevation = surfaceVoxelColumnElevationMeters(rendererSample.column);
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

    const double explorerDifferenceMeters = std::abs(explorerElevation - quantizedRendererElevation);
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

} // namespace

bool checkUnifiedSurfaceRelief() {
    const bool smoothSphere = checkUniformSmoothSphereZeroRelief();
    const bool sixRockOptical = checkSixRockOpticalAndStratigraphyBands();
    const auto evolved40Myr = buildEvolvedSnapshot(42U, 4U, 40U);
    const auto evolved1Myr = buildEvolvedSnapshot(42U, 3U, 1U);
    const auto moltenYear0 = buildEvolvedSnapshot(42U, 3U, 0U);
    if (!evolved40Myr || !evolved1Myr || !moltenYear0) {
        std::fprintf(stderr, "[unified-relief] Failed building planet snapshots.\n");
        return false;
    }
    const bool faultRegimeInvariant = checkFaultRegimeAndMorphologyInvariance(*evolved40Myr);
    const bool lipschitzContinuous = checkContinuousPerturbationLipschitz(*evolved40Myr);
    const bool unified40Myr = checkExactCrossSystemUnification(*evolved40Myr);
    const bool unified1Myr = checkExactCrossSystemUnification(*evolved1Myr);
    const bool cornerContinuity = checkCornerTileAmbientSkinTemperatureContinuity(*moltenYear0);
    return smoothSphere && sixRockOptical && faultRegimeInvariant && lipschitzContinuous && unified40Myr &&
           unified1Myr && cornerContinuity;
}

} // namespace derivean::engine::test
