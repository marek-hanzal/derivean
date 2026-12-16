#include "regional-crust-cascade/RegionalCrustCascadeTests.hpp"

#include "jolt/service/JoltLibrary.hpp"
#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ApplyStageABrittleShearLocalization.hpp"
#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"
#include "regional-crust-cascade/fn/FocusActiveFluidConduits.hpp"
#include "regional-crust-cascade/fn/RedistributeSurfaceFluidEdifices.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/fn/SolveStageAMacroTile.hpp"
#include "regional-crust-cascade/fn/SolveStageBMicroTile.hpp"
#include "regional-crust-cascade/fn/StepConservativeDryHillslope.hpp"
#include "regional-crust-cascade/fn/StepConservativeGravityCurrent.hpp"
#include "regional-crust-cascade/service/RegionalCrustCascadeCache.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/SharedSeed42SnapshotCache.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <Jolt/Jolt.h>
#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>
#include <algorithm>
#include <bit>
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

using namespace derivean::engine::regionalCrustCascade;
using namespace derivean::engine::surfaceExplorer;

[[nodiscard]] bool checkFlatSphereZeroPerturbation() {
    constexpr double radiusMeters = 6.371e6;
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, 1.0);
    if (!grid || grid->totalCellCount == 0U) {
        return false;
    }
    const std::size_t cellCount = grid->totalCellCount;
    const std::vector<double> zeroElevations(cellCount, 0.0);
    const std::vector<double> uniformTemperatures(cellCount, 260.0);
    const std::vector<glm::vec3> uniformAlbedos(cellCount, {0.42f, 0.39f, 0.35f});
    const std::vector<float> zeroDamages(cellCount, 0.0f);
    const std::vector<CellStratigraphySummary> emptyStratigraphy(cellCount);
    const auto planetary =
        buildPlanetarySurfaceRelief(grid, radiusMeters, zeroElevations, uniformTemperatures, uniformAlbedos, true,
                                    zeroElevations, zeroDamages, emptyStratigraphy, true, 1U);
    const auto sourceView = makeRegionalCrustSourceView(planetary);
    RegionalCrustCascadeCache cache{};
    const auto stageATile = cache.acquireStageATile(sourceView, 0U, 76U, 76U);
    const auto stageBTile = cache.acquireStageBTile(sourceView, 0U, 76U * 16U, 76U * 16U);
    if (!stageATile || !stageBTile || !stageATile->isTriviallyFlat || !stageBTile->isTriviallyFlat) {
        return false;
    }
    double maximumAbsoluteElevationMeters = 0.0;
    for (std::uint32_t probe = 0U; probe < 1'024U; ++probe) {
        const double coordinateU = -0.5 + static_cast<double>(probe % 32U) / 32.0;
        const double coordinateV = -0.5 + static_cast<double>(probe / 32U) / 32.0;
        const auto direction =
            simulation::crustalImpacts::cubeSphereCoordinateToUnitDirection(0U, coordinateU, coordinateV);
        const auto sample =
            sampleRegionalCascadeStage(cache, sourceView, direction, RegionalCrustTileStage::StageBMicro);
        maximumAbsoluteElevationMeters = std::max(maximumAbsoluteElevationMeters, std::abs(sample.elevationMeters));
    }
    std::printf("  [regional-cascade] flat-sphere triviallyFlat=%d/%d maxAbsElevation=%.9f m\n",
                stageATile->isTriviallyFlat ? 1 : 0, stageBTile->isTriviallyFlat ? 1 : 0,
                maximumAbsoluteElevationMeters);
    return maximumAbsoluteElevationMeters == 0.0;
}

[[nodiscard]] bool checkStrictRoeringMassConservation() {
    constexpr std::uint32_t side = 64U;
    constexpr std::size_t cellCount = static_cast<std::size_t>(side) * side;
    std::vector<float> spacingU(cellCount, 16.0f);
    std::vector<float> spacingV(cellCount, 16.0f);
    std::vector<float> cellArea(cellCount, 256.0f);
    std::vector<float> rockDamage(cellCount, 0.55f);
    std::vector<float> competence(cellCount, 0.65f);
    std::vector<float> axisU(cellCount, 0.8f);
    std::vector<float> axisV(cellCount, 0.6f);
    std::vector<float> anisotropy(cellCount, 0.7f);
    std::vector<float> elevation(cellCount, 0.0f);
    std::vector<float> talus(cellCount, 0.0f);
    std::vector<float> exhumation(cellCount, 0.0f);

    for (std::uint32_t row = 0U; row < side; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const double offsetX = static_cast<double>(column) - 31.5;
            const double offsetY = static_cast<double>(row) - 31.5;
            const double radius = std::hypot(offsetX, offsetY);
            // Steep fault scarp plus synthetic impact bowl inside closed domain.
            const double scarpHeight = (column >= 32U) ? 180.0 : 0.0;
            const double bowlDelta = (radius < 12.0) ? (-55.0 * (1.0 - (radius * radius) / 144.0)) : 0.0;
            elevation[static_cast<std::size_t>(row) * side + column] = static_cast<float>(scarpHeight + bowlDelta);
        }
    }

    double initialVolume = 0.0;
    double totalArea = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        initialVolume += static_cast<double>(elevation[cellIndex]) * static_cast<double>(cellArea[cellIndex]);
        totalArea += static_cast<double>(cellArea[cellIndex]);
    }

    ConservativeHillslopeScratch scratch{};
    const ConservativeHillslopeParameters parameters{
        .sideCells = side,
        .baseDiffusivityStepSquareMeters = 18.0f,
        .talusReferenceThicknessMeters = 1.8f,
        .intactSlopeHeadroom = 0.85f,
        .jointAnisotropyStrength = 0.65f,
        .zeroExteriorBoundaryFlux = true,
    };
    for (int step = 0; step < 16; ++step) {
        stepConservativeRoeringDryHillslope(parameters, spacingU, spacingV, cellArea, rockDamage, competence, axisU,
                                            axisV, anisotropy, elevation, talus, exhumation, scratch, nullptr);
    }

    double finalVolume = 0.0;
    float maximumTalusMeters = 0.0f;
    float maximumExhumationMeters = 0.0f;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        finalVolume += static_cast<double>(elevation[cellIndex]) * static_cast<double>(cellArea[cellIndex]);
        maximumTalusMeters = std::max(maximumTalusMeters, talus[cellIndex]);
        maximumExhumationMeters = std::max(maximumExhumationMeters, exhumation[cellIndex]);
    }
    const double meanElevationDriftMeters = std::abs(finalVolume - initialVolume) / totalArea;
    std::printf(
        "  [regional-cascade] roering-mass-conservation meanDrift=%.9e m maxTalus=%.2f m maxExhumation=%.2f m\n",
        meanElevationDriftMeters, maximumTalusMeters, maximumExhumationMeters);
    return meanElevationDriftMeters < 1.0e-5 && maximumTalusMeters > 1.0f && maximumExhumationMeters > 1.0f;
}

[[nodiscard]] bool checkFaultRegimeInvariance(const planetRun::Snapshot& evolvedSnapshot) {
    auto scrambled = std::make_shared<planetRun::Snapshot>(evolvedSnapshot);
    if (scrambled->tectonicSurface) {
        auto copyTectonic =
            std::make_shared<simulation::crustalTectonics::TectonicSurfaceState>(*scrambled->tectonicSurface);
        for (std::size_t index = 0U; index < copyTectonic->columns.size(); ++index) {
            copyTectonic->columns[index].faultRegime =
                static_cast<simulation::crustalTectonics::FaultRegime>((index * 3U + 2U) % 4U);
        }
        scrambled->tectonicSurface = copyTectonic;
    }
    const auto baselineRelief = prepareSurfaceRelief(evolvedSnapshot);
    const auto scrambledRelief = prepareSurfaceRelief(*scrambled);
    if (!baselineRelief || !scrambledRelief || !baselineRelief->planetaryCells || !scrambledRelief->planetaryCells) {
        return false;
    }
    double maximumDifferenceMeters = 0.0;
    std::uint32_t hintA = invalidDelaunayTriangleHint;
    std::uint32_t hintB = invalidDelaunayTriangleHint;
    const auto& grid = *baselineRelief->planetaryCells->grid;
    for (std::uint32_t probe = 0U; probe < 16U; ++probe) {
        const auto& cellDir = grid.cellDirections[(probe * 137U) % grid.totalCellCount];
        const glm::dvec3 direction{cellDir.coordinateX, cellDir.coordinateY, cellDir.coordinateZ};
        double heightA = 0.0;
        double heightB = 0.0;
        static_cast<void>(sampleSurfaceReliefWithHint(*baselineRelief, direction, hintA, &heightA));
        static_cast<void>(sampleSurfaceReliefWithHint(*scrambledRelief, direction, hintB, &heightB));
        maximumDifferenceMeters = std::max(maximumDifferenceMeters, std::abs(heightA - heightB));
    }
    std::printf("  [regional-cascade] fault-regime-invariance maxHeightDiff=%.9f m\n", maximumDifferenceMeters);
    return maximumDifferenceMeters == 0.0;
}

[[nodiscard]] bool checkSeamsDeterminismTimingsAndUnity(const planetRun::Snapshot& evolvedSnapshot) {
    const auto relief = prepareSurfaceRelief(evolvedSnapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid) {
        return false;
    }
    const auto& planetary = *relief->planetaryCells;
    const auto& grid = *planetary.grid;
    const auto sourceView = makeRegionalCrustSourceView(planetary);
    const std::uint32_t stageAResolution = computeStageAGridResolution(planetary.referenceRadiusMeters);
    const std::uint32_t stageBResolution = computeStageBGridResolution(planetary.referenceRadiusMeters);

    // Pick the steepest damaged escarpment edge on the evolved planet for stressful seam, timing, and parity checks.
    glm::dvec3 activeDirection{0.0, 1.0, 0.0};
    double steepestScore = -1.0;
    for (const auto& edge : grid.edges) {
        const double jump = std::abs(planetary.cellElevationsMeters[edge.firstCellIndex] -
                                     planetary.cellElevationsMeters[edge.secondCellIndex]);
        const double damage = 0.5 * (planetary.cellPlasticDamages[edge.firstCellIndex] +
                                     planetary.cellPlasticDamages[edge.secondCellIndex]);
        const double score = jump * (0.25 + damage);
        if (score > steepestScore) {
            steepestScore = score;
            const auto& first = grid.cellDirections[edge.firstCellIndex];
            const auto& second = grid.cellDirections[edge.secondCellIndex];
            activeDirection = glm::normalize(glm::dvec3{first.coordinateX + second.coordinateX,
                                                        first.coordinateY + second.coordinateY,
                                                        first.coordinateZ + second.coordinateZ});
        }
    }
    const core::Vector3Double activeCoreDir{activeDirection.x, activeDirection.y, activeDirection.z};
    const auto activeFace =
        simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(activeCoreDir, stageAResolution);
    const std::uint32_t testTileAX = std::clamp(activeFace.tileX, 1U, stageAResolution - 2U);
    const std::uint32_t testTileAY = std::clamp(activeFace.tileY, 1U, stageAResolution - 2U);
    const std::uint32_t testTileBX = testTileAX * stageBSubdivisionsPerStageA + 15U;
    const std::uint32_t testTileBY = testTileAY * stageBSubdivisionsPerStageA + 8U;

    // 1. Bitwise 1T == 4T determinism & cold solve timing (< 100 ms per tile!).
    core::WorkQueue workerQueue(4U);
    const RegionalCrustTileKey keyA{
        .sourceRunIdentity = sourceView.sourceRunIdentity,
        .sourceMatterRevision = sourceView.sourceMatterRevision,
        .sourceCrustalSurfaceRevision = sourceView.sourceCrustalSurfaceRevision,
        .faceIndex = activeFace.faceIndex,
        .stage = RegionalCrustTileStage::StageAMacro,
        .tileX = testTileAX,
        .tileY = testTileAY,
    };
    const RegionalCrustTileKey keyB{
        .sourceRunIdentity = sourceView.sourceRunIdentity,
        .sourceMatterRevision = sourceView.sourceMatterRevision,
        .sourceCrustalSurfaceRevision = sourceView.sourceCrustalSurfaceRevision,
        .faceIndex = activeFace.faceIndex,
        .stage = RegionalCrustTileStage::StageBMicro,
        .tileX = testTileBX,
        .tileY = testTileBY,
    };
    const auto tileA1T = solveStageAMacroTile(sourceView, keyA, stageAResolution, nullptr);
    const auto startA = std::chrono::steady_clock::now();
    const auto tileA4T = solveStageAMacroTile(sourceView, keyA, stageAResolution, &workerQueue);
    const double coldStageAMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startA).count();

    const auto tileB1T = solveStageBMicroTile(sourceView, tileA1T, keyB, stageBResolution, nullptr);
    const auto startB = std::chrono::steady_clock::now();
    const auto tileB4T = solveStageBMicroTile(sourceView, tileA4T, keyB, stageBResolution, &workerQueue);
    const double coldStageBMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startB).count();

    const auto tilesBitwiseEqual = [](const RegionalCrustTile& left, const RegionalCrustTile& right) noexcept {
        if (left.elevationMeters.size() != right.elevationMeters.size() ||
            left.rockDamage.size() != right.rockDamage.size() ||
            left.talusThicknessMeters.size() != right.talusThicknessMeters.size()) {
            return false;
        }
        for (std::size_t index = 0U; index < left.elevationMeters.size(); ++index) {
            if (std::bit_cast<std::uint32_t>(left.elevationMeters[index]) !=
                    std::bit_cast<std::uint32_t>(right.elevationMeters[index]) ||
                std::bit_cast<std::uint32_t>(left.rockDamage[index]) !=
                    std::bit_cast<std::uint32_t>(right.rockDamage[index]) ||
                std::bit_cast<std::uint32_t>(left.talusThicknessMeters[index]) !=
                    std::bit_cast<std::uint32_t>(right.talusThicknessMeters[index])) {
                return false;
            }
        }
        return true;
    };
    const bool bitwiseDeterministic = tilesBitwiseEqual(tileA1T, tileA4T) && tilesBitwiseEqual(tileB1T, tileB4T);

    // 2. Camera-route independence (visit A directly == visit B then A) & cache hit timing (< 0.01 ms).
    RegionalCrustCascadeCache directCache{};
    const auto directSample = sampleRegionalCascadeStage(directCache, sourceView, activeCoreDir,
                                                         RegionalCrustTileStage::StageBMicro, &workerQueue);
    RegionalCrustCascadeCache detourCache{};
    const core::Vector3Double distantDir =
        simulation::crustalImpacts::cubeSphereCoordinateToUnitDirection((activeFace.faceIndex + 1U) % 6U, 0.25, -0.35);
    static_cast<void>(sampleRegionalCascadeStage(detourCache, sourceView, distantDir,
                                                 RegionalCrustTileStage::StageBMicro, &workerQueue));
    const auto detourSample = sampleRegionalCascadeStage(detourCache, sourceView, activeCoreDir,
                                                         RegionalCrustTileStage::StageBMicro, &workerQueue);
    const bool routeIndependent = std::bit_cast<std::uint64_t>(directSample.elevationMeters) ==
                                  std::bit_cast<std::uint64_t>(detourSample.elevationMeters);

    constexpr int cacheProbeCount = 10'000;
    double sinkElevation = 0.0;
    const auto hitStart = std::chrono::steady_clock::now();
    for (int probe = 0; probe < cacheProbeCount; ++probe) {
        sinkElevation +=
            sampleRegionalCascadeStage(directCache, sourceView, activeCoreDir, RegionalCrustTileStage::StageBMicro)
                .elevationMeters;
    }
    const double meanCacheHitMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - hitStart).count() /
        static_cast<double>(cacheProbeCount);
    if (!std::isfinite(sinkElevation)) {
        return false;
    }

    // 3. Seamless tile boundary continuity across Stage A seam, Stage B seam (coincident with Stage A seam!), and
    //    cube-face edge seam (< 0.05 m).
    const double stageASeamU =
        -1.0 + 2.0 * static_cast<double>(testTileAX + 1U) / static_cast<double>(stageAResolution);
    const double stageBSeamU =
        -1.0 + 2.0 * static_cast<double>(testTileBX + 1U) / static_cast<double>(stageBResolution);
    const double microEpsilon = 1.0e-10;
    double maximumStageASeamStepMeters = 0.0;
    double maximumStageBSeamStepMeters = 0.0;
    double maximumFaceSeamStepMeters = 0.0;
    for (int sampleSlot = 0; sampleSlot < 32; ++sampleSlot) {
        const double fraction = (static_cast<double>(sampleSlot) + 0.5) / 32.0;
        const double sampleVStageA =
            -1.0 + 2.0 * (static_cast<double>(testTileAY) + fraction) / static_cast<double>(stageAResolution);
        const auto leftA = simulation::crustalImpacts::cubeSphereCoordinateToUnitDirection(
            activeFace.faceIndex, stageASeamU - microEpsilon, sampleVStageA);
        const auto rightA = simulation::crustalImpacts::cubeSphereCoordinateToUnitDirection(
            activeFace.faceIndex, stageASeamU + microEpsilon, sampleVStageA);
        maximumStageASeamStepMeters =
            std::max(maximumStageASeamStepMeters,
                     std::abs(sampleRegionalCascadeStage(directCache, sourceView, leftA,
                                                         RegionalCrustTileStage::StageAMacro, &workerQueue)
                                  .elevationMeters -
                              sampleRegionalCascadeStage(directCache, sourceView, rightA,
                                                         RegionalCrustTileStage::StageAMacro, &workerQueue)
                                  .elevationMeters));

        const double sampleVStageB =
            -1.0 + 2.0 * (static_cast<double>(testTileBY) + fraction) / static_cast<double>(stageBResolution);
        const auto leftB = simulation::crustalImpacts::cubeSphereCoordinateToUnitDirection(
            activeFace.faceIndex, stageBSeamU - microEpsilon, sampleVStageB);
        const auto rightB = simulation::crustalImpacts::cubeSphereCoordinateToUnitDirection(
            activeFace.faceIndex, stageBSeamU + microEpsilon, sampleVStageB);
        maximumStageBSeamStepMeters =
            std::max(maximumStageBSeamStepMeters,
                     std::abs(sampleRegionalCascadeStage(directCache, sourceView, leftB,
                                                         RegionalCrustTileStage::StageBMicro, &workerQueue)
                                  .elevationMeters -
                              sampleRegionalCascadeStage(directCache, sourceView, rightB,
                                                         RegionalCrustTileStage::StageBMicro, &workerQueue)
                                  .elevationMeters));

        // Cross-face +X/+Y cube edge seam at u = 1.0 +/- microEpsilon.
        const double faceSeamV = -0.3 + 0.6 * fraction;
        const auto faceSideA =
            simulation::crustalImpacts::cubeSphereCoordinateToUnitDirection(0U, 1.0 - microEpsilon, faceSeamV);
        const auto faceSideB =
            simulation::crustalImpacts::cubeSphereCoordinateToUnitDirection(0U, 1.0 + microEpsilon, faceSeamV);
        maximumFaceSeamStepMeters =
            std::max(maximumFaceSeamStepMeters,
                     std::abs(sampleRegionalCascadeStage(directCache, sourceView, faceSideA,
                                                         RegionalCrustTileStage::StageBMicro, &workerQueue)
                                  .elevationMeters -
                              sampleRegionalCascadeStage(directCache, sourceView, faceSideB,
                                                         RegionalCrustTileStage::StageBMicro, &workerQueue)
                                  .elevationMeters));
    }

    // 4. Exact cross-system unity (render == explorer == Jolt == fluidBed == 0.000000 m).
    const double radiusMeters = evolvedSnapshot.reference.meanSurfaceRadiusMeters;
    const auto explorer = placeSurfaceExplorer(activeDirection);
    std::uint32_t renderHint = invalidDelaunayTriangleHint;
    double renderContinuousElevation = 0.0;
    const auto renderSample =
        sampleSurfaceReliefWithHint(*relief, activeDirection, renderHint, &renderContinuousElevation);
    const double renderQuantizedElevation = surfaceVoxelColumnElevationMeters(renderSample.column);
    const double explorerElevation = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief.get());

    const auto unifiedSampler = UnifiedAuthoritativeElevationSampler::create(evolvedSnapshot);
    std::uint32_t samplerHint = invalidDelaunayTriangleHint;
    const double fluidBedElevation = unifiedSampler.sampleElevationMeters(activeDirection, samplerHint);

    const jolt::JoltLibrary joltLibrary{};
    const auto collisionShape = buildSurfaceCollisionTile(explorer, relief.get(), radiusMeters, glm::ivec2{0, 0});
    if (!collisionShape) {
        return false;
    }
    const glm::dvec2 cellCenter = readSurfaceVoxelCellCenterMeters({0, 0});
    const glm::dvec3 cellCenterDirection = glm::normalize(
        surfaceDirectionToWorld(explorer, {cellCenter.x / radiusMeters, 1.0, cellCenter.y / radiusMeters}));
    std::uint32_t cellHint = invalidDelaunayTriangleHint;
    const double expectedVoxelTopMeters =
        surfaceVoxelColumnElevationMeters(sampleSurfaceReliefWithHint(*relief, cellCenterDirection, cellHint).column);
    const float rayStartY = static_cast<float>(expectedVoxelTopMeters + 50.0);
    const JPH::RayCast ray{JPH::Vec3{static_cast<float>(cellCenter.x), rayStartY, static_cast<float>(cellCenter.y)},
                           JPH::Vec3{0.0f, -100.0f, 0.0f}};
    JPH::RayCastResult hit{};
    const bool hitTerrain = collisionShape->CastRay(ray, JPH::SubShapeIDCreator{}, hit);
    const double joltTopMeters =
        hitTerrain ? (static_cast<double>(rayStartY) - 100.0 * static_cast<double>(hit.mFraction)) : 0.0;

    const double explorerDifference = std::abs(explorerElevation - renderQuantizedElevation);
    const double fluidBedDifference = std::abs(fluidBedElevation - renderContinuousElevation);
    const double joltDifference = std::abs(joltTopMeters - expectedVoxelTopMeters);

    std::printf("  [regional-cascade] determinism 1T==4T=%d routeIndependent=%d | coldA=%.2f ms coldB=%.2f ms "
                "hit=%.5f ms\n",
                bitwiseDeterministic ? 1 : 0, routeIndependent ? 1 : 0, coldStageAMilliseconds, coldStageBMilliseconds,
                meanCacheHitMilliseconds);
    std::printf("  [regional-cascade] seams stageA=%.6f m stageB=%.6f m cubeFace=%.6f m | unity explorer=%.9f m "
                "fluidBed=%.9f m jolt=%.6f m\n",
                maximumStageASeamStepMeters, maximumStageBSeamStepMeters, maximumFaceSeamStepMeters, explorerDifference,
                fluidBedDifference, joltDifference);
    return bitwiseDeterministic && routeIndependent && coldStageAMilliseconds < 100.0 &&
           coldStageBMilliseconds < 100.0 && meanCacheHitMilliseconds < 0.01 && maximumStageASeamStepMeters < 0.05 &&
           maximumStageBSeamStepMeters < 0.05 && maximumFaceSeamStepMeters < 0.05 && hitTerrain &&
           explorerDifference == 0.0 && fluidBedDifference == 0.0 && joltDifference < 1.0e-3;
}

[[nodiscard]] bool checkActiveConduitStefanBoltzmannAndPoiCoherence(const planetRun::Snapshot& evolvedSnapshot) {
    if (!evolvedSnapshot.crustalSurface || !evolvedSnapshot.sample || !evolvedSnapshot.sample->matter ||
        !evolvedSnapshot.sample->matter->grid) {
        return false;
    }

    // 1. Verify legacy morphologyMemory volcanicVentTemperatureKelvin NEVER fabricates an Active POI on cold crust.
    auto coldLegacySnapshot = std::make_shared<planetRun::Snapshot>(evolvedSnapshot);
    auto coldCrustal =
        std::make_shared<simulation::crustalSurface::CrustalSurfaceState>(*evolvedSnapshot.crustalSurface);
    std::fill(coldCrustal->surfaceFluidHeatFluxWattsPerSquareMeter.begin(),
              coldCrustal->surfaceFluidHeatFluxWattsPerSquareMeter.end(), 0.0f);
    std::fill(coldCrustal->surfaceSkinTemperatureKelvin.begin(), coldCrustal->surfaceSkinTemperatureKelvin.end(),
              280.0f);
    coldLegacySnapshot->crustalSurface = coldCrustal;
    auto fakeHotMemory = std::make_shared<simulation::crustalTectonics::PlanetaryMorphologyMemory>();
    fakeHotMemory->revision = 999U;
    fakeHotMemory->columns.resize(evolvedSnapshot.sample->matter->grid->totalCellCount);
    for (auto& column : fakeHotMemory->columns) {
        column.cumulativeVolcanicVolumeCubicMeters = 8.0e14;
        column.volcanicVentTemperatureKelvin = 1'650.0;
    }
    auto coldContinuation = evolvedSnapshot.sample->continuation;
    coldContinuation.morphologyMemory = fakeHotMemory;
    coldContinuation.crustalSurface = coldCrustal;
    coldLegacySnapshot->sample =
        std::make_shared<const planetRun::PlanetSampleStore::Sample>(planetRun::PlanetSampleStore::Sample{
            evolvedSnapshot.sample->matter, evolvedSnapshot.sample->time, std::move(coldContinuation)});
    const auto coldCatalog = planetPointOfInterest::extractPlanetPointsOfInterest(*coldLegacySnapshot, 42U);
    bool fabricatedActiveOrDormant = false;
    for (const auto& poi : coldCatalog.pointsOfInterest) {
        if (poi.category == planetPointOfInterest::PointOfInterestCategory::Volcano &&
            (poi.detailSummary.starts_with("Active") || poi.detailSummary.starts_with("Dormant"))) {
            fabricatedActiveOrDormant = true;
        }
    }

    // 2. Verify Stefan-Boltzmann radiating-area conservation on an active fluid conduit (q_fluid = 2.0 W/m^2).
    const auto relief = prepareSurfaceRelief(*coldLegacySnapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid) {
        return false;
    }
    const std::uint32_t targetCell = coldCrustal->cellCount / 5U;
    auto activeCrustal = std::make_shared<simulation::crustalSurface::CrustalSurfaceState>(*coldCrustal);
    activeCrustal->surfaceFluidHeatFluxWattsPerSquareMeter[targetCell] = 2.0f;
    activeCrustal->emplacedSurfaceFluidThicknessMeters[targetCell] = 35.0f;
    activeCrustal->plasticDamage[targetCell] = std::max(activeCrustal->plasticDamage[targetCell], 0.55f);
    auto activeSnapshot = std::make_shared<planetRun::Snapshot>(*coldLegacySnapshot);
    activeSnapshot->crustalSurface = activeCrustal;
    auto activeContinuation = coldLegacySnapshot->sample->continuation;
    activeContinuation.crustalSurface = activeCrustal;
    activeSnapshot->sample =
        std::make_shared<const planetRun::PlanetSampleStore::Sample>(planetRun::PlanetSampleStore::Sample{
            evolvedSnapshot.sample->matter, evolvedSnapshot.sample->time, std::move(activeContinuation)});
    const auto activeRelief = prepareSurfaceRelief(*activeSnapshot);
    if (!activeRelief || !activeRelief->planetaryCells || !activeRelief->planetaryCells->grid) {
        return false;
    }
    const auto& cellDir = activeRelief->planetaryCells->grid->cellDirections[targetCell];
    const auto face = simulation::crustalImpacts::projectUnitDirectionToCubeSphereFace(cellDir);
    const std::uint32_t stageBResolution =
        computeStageBGridResolution(activeRelief->planetaryCells->referenceRadiusMeters);
    const std::uint32_t tileX =
        std::min(static_cast<std::uint32_t>(std::max(0.5 * (face.coordinateU + 1.0) * stageBResolution, 0.0)),
                 stageBResolution - 1U);
    const std::uint32_t tileY =
        std::min(static_cast<std::uint32_t>(std::max(0.5 * (face.coordinateV + 1.0) * stageBResolution, 0.0)),
                 stageBResolution - 1U);
    const auto coldSourceView = makeRegionalCrustSourceView(*relief->planetaryCells);
    const auto activeSourceView = makeRegionalCrustSourceView(*activeRelief->planetaryCells);
    RegionalCrustCascadeCache coldCache{};
    RegionalCrustCascadeCache activeCache{};
    const auto coldTile = coldCache.acquireStageBTile(coldSourceView, face.faceIndex, tileX, tileY, nullptr);
    const auto activeTile = activeCache.acquireStageBTile(activeSourceView, face.faceIndex, tileX, tileY, nullptr);
    if (!coldTile || !activeTile) {
        return false;
    }
    std::size_t hotCellCount = 0U;
    float peakRadiantTemperatureKelvin = 0.0f;
    for (const float temperature : activeTile->radiantTemperatureOverrideKelvin) {
        if (temperature > 1'000.0f) {
            ++hotCellCount;
            peakRadiantTemperatureKelvin = std::max(peakRadiantTemperatureKelvin, temperature);
        }
    }
    const bool coldZeroOverhead =
        !coldTile->hasActiveFluidConduit && coldTile->radiantTemperatureOverrideKelvin.empty();
    const bool activeLocalizedConduit = activeTile->hasActiveFluidConduit && hotCellCount > 0U &&
                                        hotCellCount < 2'000U && peakRadiantTemperatureKelvin >= 1'100.0f;

    std::printf("  [regional-cascade] stefan-boltzmann-conduit coldZero=%d active=%d hotCells=%zu peakT=%.1f K "
                "poiNoLegacyFabrication=%d\n",
                coldZeroOverhead ? 1 : 0, activeTile->hasActiveFluidConduit ? 1 : 0, hotCellCount,
                peakRadiantTemperatureKelvin, !fabricatedActiveOrDormant ? 1 : 0);
    return !fabricatedActiveOrDormant && coldZeroOverhead && activeLocalizedConduit;
}

struct TileSlopeReliefStats {
    double maximumSlopeDegrees = 0.0;
    double coreReliefMeters = 0.0;
};

[[nodiscard]] TileSlopeReliefStats measureTileCoreSlopeAndRelief(const RegionalCrustTile& tile,
                                                                 double cellSpacingMeters) noexcept {
    TileSlopeReliefStats stats{};
    if (tile.elevationMeters.size() != regionalTileTotalCellCount || !(cellSpacingMeters > 0.0)) {
        return stats;
    }
    const std::uint32_t side = tile.totalSideCells;
    const std::uint32_t begin = tile.haloCells;
    const std::uint32_t end = tile.haloCells + tile.coreSideCells;
    double minimumElevation = std::numeric_limits<double>::infinity();
    double maximumElevation = -std::numeric_limits<double>::infinity();
    double maximumSlope = 0.0;
    const double inverseSpacing = 1.0 / cellSpacingMeters;
    for (std::uint32_t row = begin; row < end; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * side;
        for (std::uint32_t column = begin; column < end; ++column) {
            const std::size_t center = rowOffset + column;
            const double centerElevation = static_cast<double>(tile.elevationMeters[center]);
            minimumElevation = std::min(minimumElevation, centerElevation);
            maximumElevation = std::max(maximumElevation, centerElevation);
            const double slopeU =
                (static_cast<double>(tile.elevationMeters[center + 1U]) - centerElevation) * inverseSpacing;
            const double slopeV =
                (static_cast<double>(tile.elevationMeters[center + side]) - centerElevation) * inverseSpacing;
            maximumSlope = std::max(maximumSlope, std::hypot(slopeU, slopeV));
        }
    }
    stats.maximumSlopeDegrees = std::atan(maximumSlope) * (180.0 / std::numbers::pi);
    stats.coreReliefMeters = std::isfinite(minimumElevation) ? (maximumElevation - minimumElevation) : 0.0;
    return stats;
}

[[nodiscard]] bool checkStageAConvergentRidgeAndDivergentRiftGeology() {
    constexpr double radiusMeters = 6.371e6;
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, 1.0);
    if (!grid || grid->totalCellCount == 0U) {
        return false;
    }
    const std::uint32_t cellCount = grid->totalCellCount;
    simulation::crustalSurface::CrustalSurfaceState syntheticCrustal{};
    syntheticCrustal.subdivisionLevel = 4U;
    syntheticCrustal.mantleSubdivisionLevel = 2U;
    syntheticCrustal.cellCount = cellCount;
    syntheticCrustal.revision = 1U;
    syntheticCrustal.planetRadiusMeters = radiusMeters;
    syntheticCrustal.surfaceElevationMeters.assign(cellCount, 0.0f);
    syntheticCrustal.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0f);
    syntheticCrustal.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0f);
    syntheticCrustal.plasticDamage.assign(cellCount, 0.0f);
    syntheticCrustal.strainRateInvariantPerSecond.assign(cellCount, 0.0f);
    syntheticCrustal.surfaceSkinTemperatureKelvin.assign(cellCount, 280.0f);
    syntheticCrustal.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0f);
    syntheticCrustal.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0f);
    for (std::uint32_t layer = 0U; layer < simulation::crustalSurface::crustalStratigraphyLayerCount; ++layer) {
        syntheticCrustal.layerThicknessMeters[layer].assign(cellCount, 4'500.0f);
        syntheticCrustal.layerPrimarySpeciesKeys[layer].assign(cellCount, 0U);
        syntheticCrustal.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
        syntheticCrustal.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
    }

    // Convergent shortening zone around (+1, 0, 0); extensional rift zone around (-1, 0, 0); calm poles.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const double longitude = std::atan2(direction.coordinateZ, direction.coordinateX);
        const double latitude = std::asin(std::clamp(direction.coordinateY, -1.0, 1.0));
        if (direction.coordinateX > 0.35 && std::abs(latitude) < 0.65) {
            const double envelope = std::exp(-((latitude * latitude) / (0.28 * 0.28)));
            syntheticCrustal.plasticDamage[cellIndex] = static_cast<float>(0.80 * envelope);
            syntheticCrustal.strainRateInvariantPerSecond[cellIndex] = static_cast<float>(3.5e-15 * envelope);
            syntheticCrustal.plateVelocityNorthMetersPerSecond[cellIndex] =
                static_cast<float>(-1.8e-9 * std::tanh(latitude / 0.14));
            syntheticCrustal.surfaceElevationMeters[cellIndex] = static_cast<float>(900.0 * envelope);
        } else if (direction.coordinateX < -0.35 && std::abs(latitude) < 0.65) {
            const double envelope = std::exp(-((latitude * latitude) / (0.28 * 0.28)));
            syntheticCrustal.plasticDamage[cellIndex] = static_cast<float>(0.80 * envelope);
            syntheticCrustal.strainRateInvariantPerSecond[cellIndex] = static_cast<float>(3.5e-15 * envelope);
            syntheticCrustal.plateVelocityNorthMetersPerSecond[cellIndex] =
                static_cast<float>(+1.8e-9 * std::tanh(latitude / 0.14));
            syntheticCrustal.surfaceElevationMeters[cellIndex] = static_cast<float>(-350.0 * envelope);
        }
        static_cast<void>(longitude);
    }

    const std::vector<double> elevations(syntheticCrustal.surfaceElevationMeters.begin(),
                                         syntheticCrustal.surfaceElevationMeters.end());
    const std::vector<double> temperatures(cellCount, 280.0);
    const std::vector<glm::vec3> albedos(cellCount, {0.32f, 0.29f, 0.26f});
    std::vector<CellStratigraphySummary> stratigraphy(cellCount);
    for (auto& cell : stratigraphy) {
        cell.upperLayerThicknessesMeters = {120.0f, 350.0f, 600.0f};
        cell.layerCompetence = {0.92f, 0.55f, 0.80f, 0.85f};
    }

    auto planetary = buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, temperatures, albedos, true,
                                                 elevations, syntheticCrustal.plasticDamage, stratigraphy, true, 7U);
    planetary.crustalSurface =
        std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(syntheticCrustal);
    const auto sourceView = makeRegionalCrustSourceView(planetary);

    const std::uint32_t stageAResolution = computeStageAGridResolution(radiusMeters);
    const auto convergentTile = simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(
        core::Vector3Double{1.0, 0.0, 0.0}, stageAResolution);
    const auto divergentTile = simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(
        core::Vector3Double{-1.0, 0.0, 0.0}, stageAResolution);
    const auto calmPoleTile = simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(
        core::Vector3Double{0.0, 1.0, 0.0}, stageAResolution);

    const RegionalCrustTileKey convergentKey{.sourceRunIdentity = 1U,
                                             .faceIndex = convergentTile.faceIndex,
                                             .stage = RegionalCrustTileStage::StageAMacro,
                                             .tileX = convergentTile.tileX,
                                             .tileY = convergentTile.tileY};
    const RegionalCrustTileKey divergentKey{.sourceRunIdentity = 1U,
                                            .faceIndex = divergentTile.faceIndex,
                                            .stage = RegionalCrustTileStage::StageAMacro,
                                            .tileX = divergentTile.tileX,
                                            .tileY = divergentTile.tileY};
    const RegionalCrustTileKey calmKey{.sourceRunIdentity = 1U,
                                       .faceIndex = calmPoleTile.faceIndex,
                                       .stage = RegionalCrustTileStage::StageAMacro,
                                       .tileX = calmPoleTile.tileX,
                                       .tileY = calmPoleTile.tileY};

    core::WorkQueue workerQueue(4U);
    const auto tileConvergent = solveStageAMacroTile(sourceView, convergentKey, stageAResolution, &workerQueue);
    const auto tileDivergent = solveStageAMacroTile(sourceView, divergentKey, stageAResolution, &workerQueue);
    const auto tileCalmPole = solveStageAMacroTile(sourceView, calmKey, stageAResolution, &workerQueue);

    const auto convergentStats = measureTileCoreSlopeAndRelief(tileConvergent, targetStageACellSpacingMeters);
    const auto divergentStats = measureTileCoreSlopeAndRelief(tileDivergent, targetStageACellSpacingMeters);

    // Closed-domain finite-volume mean-elevation conservation check for brittle flux divergence.
    constexpr std::uint32_t side = 64U;
    constexpr std::size_t closedCells = static_cast<std::size_t>(side) * side;
    const std::vector<float> spacing(closedCells, 256.0f);
    const std::vector<float> area(closedCells, 256.0f * 256.0f);
    const std::vector<glm::vec3> tangentU(closedCells, {1.0f, 0.0f, 0.0f});
    const std::vector<glm::vec3> tangentV(closedCells, {0.0f, 1.0f, 0.0f});
    std::vector<glm::vec3> flux(closedCells, {0.0f, 0.0f, 0.0f});
    for (std::uint32_t row = 4U; row + 4U < side; ++row) {
        for (std::uint32_t column = 4U; column + 4U < side; ++column) {
            const double phase = (static_cast<double>(column) - 32.0) * 0.35;
            const double envelope = std::exp(-std::pow((static_cast<double>(column) - 32.0) / 14.0, 2.0));
            flux[static_cast<std::size_t>(row) * side + column] = {
                static_cast<float>(1.2e6 * envelope * std::sin(phase)), 0.0f, 0.0f};
        }
    }
    std::vector<float> closedElevation(closedCells, 100.0f);
    std::vector<float> deltaElevation;
    applyConservativeVectorFluxDivergence(side, spacing, spacing, area, tangentU, tangentV, flux, true, closedElevation,
                                          deltaElevation, &workerQueue);
    double sumElevationDelta = 0.0;
    for (const float delta : deltaElevation) {
        sumElevationDelta += static_cast<double>(delta);
    }
    const double meanElevationDriftMeters = std::abs(sumElevationDelta) / static_cast<double>(closedCells);

    std::printf("  [regional-cascade] steep-geology convergent(maxSlope=%.1f deg relief=%.0f m) "
                "divergent(maxSlope=%.1f deg relief=%.0f m) calmFlat=%d fluxMeanDrift=%.3e m\n",
                convergentStats.maximumSlopeDegrees, convergentStats.coreReliefMeters,
                divergentStats.maximumSlopeDegrees, divergentStats.coreReliefMeters,
                tileCalmPole.isTriviallyFlat ? 1 : 0, meanElevationDriftMeters);
    return convergentStats.maximumSlopeDegrees >= 20.0 && convergentStats.coreReliefMeters >= 250.0 &&
           divergentStats.maximumSlopeDegrees >= 20.0 && divergentStats.coreReliefMeters >= 250.0 &&
           tileCalmPole.isTriviallyFlat && meanElevationDriftMeters < 1.0e-4;
}

[[nodiscard]] bool checkConservedVolumeFluidEdificeAndViscosityContrast() {
    constexpr std::uint32_t side = 64U;
    constexpr std::size_t cellCount = static_cast<std::size_t>(side) * side;
    const std::vector<float> spacing(cellCount, 256.0f);
    const std::vector<float> area(cellCount, 256.0f * 256.0f);
    const std::vector<float> density(cellCount, 2'950.0f);
    std::vector<float> damage(cellCount, 0.1f);
    for (std::uint32_t row = 0U; row < side; ++row) {
        for (std::uint32_t column = 0U; column < side; ++column) {
            const double distanceSquared =
                std::pow(static_cast<double>(column) - 32.0, 2.0) + std::pow(static_cast<double>(row) - 32.0, 2.0);
            damage[static_cast<std::size_t>(row) * side + column] =
                static_cast<float>(0.85 * std::exp(-distanceSquared / 120.0));
        }
    }

    const auto evaluateViscosityCase = [&](float viscosityPascalSeconds, double& relativeVolumeErrorOut,
                                           double& maximumSlopeDegreesOut, double& reliefMetersOut) {
        std::vector<float> elevation(cellCount, 30.0f);
        std::vector<float> fluid(cellCount, 30.0f);
        const std::vector<float> viscosity(cellCount, viscosityPascalSeconds);
        double initialVolume = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            initialVolume += static_cast<double>(fluid[cellIndex]) * static_cast<double>(area[cellIndex]);
        }

        redistributeFlatFluidSheetToConduitEdifice(side, spacing, spacing, area, damage, viscosity, elevation, fluid);
        ConservativeHillslopeScratch scratch{};
        for (int step = 0; step < 4; ++step) {
            stepConservativeSurfaceFluidGravityCurrent(side, 9.81, 300.0, spacing, spacing, area, density, viscosity,
                                                       elevation, fluid, scratch, nullptr);
        }

        double finalVolume = 0.0;
        double maximumSlope = 0.0;
        float minimumElevation = elevation.front();
        float maximumElevation = elevation.front();
        for (std::uint32_t row = 1U; row + 1U < side; ++row) {
            for (std::uint32_t column = 1U; column + 1U < side; ++column) {
                const std::size_t center = static_cast<std::size_t>(row) * side + column;
                minimumElevation = std::min(minimumElevation, elevation[center]);
                maximumElevation = std::max(maximumElevation, elevation[center]);
                const double slopeU = std::abs(elevation[center + 1U] - elevation[center]) / 256.0;
                const double slopeV = std::abs(elevation[center + side] - elevation[center]) / 256.0;
                maximumSlope = std::max(maximumSlope, std::hypot(slopeU, slopeV));
            }
        }
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            finalVolume += static_cast<double>(fluid[cellIndex]) * static_cast<double>(area[cellIndex]);
        }
        relativeVolumeErrorOut = std::abs(finalVolume - initialVolume) / std::max(initialVolume, 1.0);
        maximumSlopeDegreesOut = std::atan(maximumSlope) * (180.0 / std::numbers::pi);
        reliefMetersOut = static_cast<double>(maximumElevation - minimumElevation);
    };

    double lowViscosityError = 0.0;
    double lowViscositySlope = 0.0;
    double lowViscosityRelief = 0.0;
    evaluateViscosityCase(100.0f, lowViscosityError, lowViscositySlope, lowViscosityRelief);

    double highViscosityError = 0.0;
    double highViscositySlope = 0.0;
    double highViscosityRelief = 0.0;
    evaluateViscosityCase(1.0e6f, highViscosityError, highViscositySlope, highViscosityRelief);

    std::printf("  [regional-cascade] fluid-edifice lowVisc(err=%.2e slope=%.1f deg relief=%.0f m) "
                "highVisc(err=%.2e slope=%.1f deg relief=%.0f m)\n",
                lowViscosityError, lowViscositySlope, lowViscosityRelief, highViscosityError, highViscositySlope,
                highViscosityRelief);
    return lowViscosityError < 1.0e-4 && highViscosityError < 1.0e-4 && lowViscositySlope >= 10.0 &&
           highViscositySlope > lowViscositySlope;
}

void printSeed42PlateAndSteepReliefDiagnostics(const planetRun::Snapshot& evolvedSnapshot) {
    const auto relief = prepareSurfaceRelief(evolvedSnapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid || !evolvedSnapshot.crustalSurface) {
        return;
    }
    const auto& planetary = *relief->planetaryCells;
    const auto& grid = *planetary.grid;
    const auto& crustal = *evolvedSnapshot.crustalSurface;
    const auto sourceView = makeRegionalCrustSourceView(planetary);

    double maximumSpeedCentimetersPerYear = 0.0;
    float maximumDamage = 0.0f;
    float maximumStrainRate = 0.0f;
    float maximumFluidMeters = 0.0f;
    float minimumElevation = std::numeric_limits<float>::infinity();
    float maximumElevation = -std::numeric_limits<float>::infinity();
    std::uint32_t peakStrainCell = 0U;
    std::uint32_t peakFluidCell = 0U;
    double peakStrainScore = -1.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < crustal.cellCount; ++cellIndex) {
        const double speed = std::hypot(static_cast<double>(crustal.plateVelocityEastMetersPerSecond[cellIndex]),
                                        static_cast<double>(crustal.plateVelocityNorthMetersPerSecond[cellIndex])) *
                             3.15576e9;
        maximumSpeedCentimetersPerYear = std::max(maximumSpeedCentimetersPerYear, speed);
        const float damage = crustal.plasticDamage[cellIndex];
        const float strainRate = crustal.strainRateInvariantPerSecond[cellIndex];
        const float fluid = crustal.emplacedSurfaceFluidThicknessMeters[cellIndex];
        const float elevation = crustal.surfaceElevationMeters[cellIndex];
        maximumDamage = std::max(maximumDamage, damage);
        maximumStrainRate = std::max(maximumStrainRate, strainRate);
        minimumElevation = std::min(minimumElevation, elevation);
        maximumElevation = std::max(maximumElevation, elevation);
        const double combinedFaultScore =
            static_cast<double>(damage) + static_cast<double>(strainRate) / referenceTectonicStrainRatePerSecond;
        if (combinedFaultScore > peakStrainScore) {
            peakStrainScore = combinedFaultScore;
            peakStrainCell = cellIndex;
        }
        if (fluid > maximumFluidMeters) {
            maximumFluidMeters = fluid;
            peakFluidCell = cellIndex;
        }
    }

    const std::uint32_t stageAResolution = computeStageAGridResolution(planetary.referenceRadiusMeters);
    const std::uint32_t stageBResolution = computeStageBGridResolution(planetary.referenceRadiusMeters);
    core::WorkQueue workerQueue(4U);

    const auto probeSite = [&](std::uint32_t cellIndex, TileSlopeReliefStats& stageAOut,
                               TileSlopeReliefStats& stageBOut) {
        const auto& direction = grid.cellDirections[cellIndex];
        const auto faceA =
            simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(direction, stageAResolution);
        const auto faceB =
            simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(direction, stageBResolution);
        const RegionalCrustTileKey keyA{.sourceRunIdentity = sourceView.sourceRunIdentity,
                                        .sourceMatterRevision = sourceView.sourceMatterRevision,
                                        .sourceCrustalSurfaceRevision = sourceView.sourceCrustalSurfaceRevision,
                                        .faceIndex = faceA.faceIndex,
                                        .stage = RegionalCrustTileStage::StageAMacro,
                                        .tileX = faceA.tileX,
                                        .tileY = faceA.tileY};
        const RegionalCrustTileKey keyB{.sourceRunIdentity = sourceView.sourceRunIdentity,
                                        .sourceMatterRevision = sourceView.sourceMatterRevision,
                                        .sourceCrustalSurfaceRevision = sourceView.sourceCrustalSurfaceRevision,
                                        .faceIndex = faceB.faceIndex,
                                        .stage = RegionalCrustTileStage::StageBMicro,
                                        .tileX = faceB.tileX,
                                        .tileY = faceB.tileY};
        const auto tileA = solveStageAMacroTile(sourceView, keyA, stageAResolution, &workerQueue);
        const auto tileB = solveStageBMicroTile(sourceView, tileA, keyB, stageBResolution, &workerQueue);
        stageAOut = measureTileCoreSlopeAndRelief(tileA, targetStageACellSpacingMeters);
        stageBOut = measureTileCoreSlopeAndRelief(tileB, targetStageBCellSpacingMeters);
    };

    TileSlopeReliefStats faultStageA{};
    TileSlopeReliefStats faultStageB{};
    probeSite(peakStrainCell, faultStageA, faultStageB);

    TileSlopeReliefStats fluidStageA{};
    TileSlopeReliefStats fluidStageB{};
    if (maximumFluidMeters > 0.0f) {
        probeSite(peakFluidCell, fluidStageA, fluidStageB);
    }

    std::printf("  [seed42-10Myr] plateness=%.3f rigidArea=%.3f maxSpeed=%.3f cm/yr maxDamage=%.3f "
                "maxStrain=%.2e 1/s elevSpan=%.0f m maxFluid=%.1f m\n",
                crustal.platenessMetric, crustal.rigidInteriorAreaFraction, maximumSpeedCentimetersPerYear,
                maximumDamage, maximumStrainRate, static_cast<double>(maximumElevation - minimumElevation),
                maximumFluidMeters);
    std::printf("  [seed42-10Myr] peakFaultSite StageA(maxSlope=%.1f deg relief=%.0f m) "
                "StageB(maxSlope=%.1f deg relief=%.0f m)\n",
                faultStageA.maximumSlopeDegrees, faultStageA.coreReliefMeters, faultStageB.maximumSlopeDegrees,
                faultStageB.coreReliefMeters);
    std::printf("  [seed42-10Myr] peakFluidSite StageA(maxSlope=%.1f deg relief=%.0f m) "
                "StageB(maxSlope=%.1f deg relief=%.0f m)\n",
                fluidStageA.maximumSlopeDegrees, fluidStageA.coreReliefMeters, fluidStageB.maximumSlopeDegrees,
                fluidStageB.coreReliefMeters);
}

} // namespace

bool checkRegionalCrustCascade() {
    const bool flatZero = checkFlatSphereZeroPerturbation();
    const bool massConserved = checkStrictRoeringMassConservation();
    const bool steepGeology = checkStageAConvergentRidgeAndDivergentRiftGeology();
    const bool fluidEdifice = checkConservedVolumeFluidEdificeAndViscosityContrast();
    const auto evolved15Myr = acquireSharedSeed42EvolvedSnapshot();
    if (!evolved15Myr) {
        std::fprintf(stderr, "[regional-cascade] Failed building 15 Myr snapshot.\n");
        return false;
    }
    printSeed42PlateAndSteepReliefDiagnostics(*evolved15Myr);
    const bool faultRegimeInvariant = checkFaultRegimeInvariance(*evolved15Myr);
    const bool seamsAndUnity = checkSeamsDeterminismTimingsAndUnity(*evolved15Myr);
    const bool conduitAndPoi = checkActiveConduitStefanBoltzmannAndPoiCoherence(*evolved15Myr);
    return flatZero && massConserved && steepGeology && fluidEdifice && faultRegimeInvariant && seamsAndUnity &&
           conduitAndPoi;
}

} // namespace derivean::engine::test
