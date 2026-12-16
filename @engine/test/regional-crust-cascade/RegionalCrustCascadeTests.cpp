#include "regional-crust-cascade/RegionalCrustCascadeTests.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ApplyStageABrittleShearLocalization.hpp"
#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"
#include "regional-crust-cascade/fn/FocusActiveFluidConduits.hpp"
#include "regional-crust-cascade/fn/ReadRegionalCrustSourceCell.hpp"
#include "regional-crust-cascade/fn/RedistributeSurfaceFluidEdifices.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/fn/SampleRegionalCrustTile.hpp"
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
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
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

[[nodiscard]] std::uint32_t countSignificantCrossSectionExtrema(const RegionalCrustTile& tile,
                                                                double prominenceThresholdMeters,
                                                                bool includeRowSweep = true,
                                                                bool removeLinearTrend = false) noexcept {
    if (tile.elevationMeters.size() != regionalTileTotalCellCount) {
        return 0U;
    }
    const std::uint32_t side = tile.totalSideCells;
    const std::uint32_t begin = tile.haloCells;
    const std::uint32_t end = tile.haloCells + tile.coreSideCells;
    const std::uint32_t centerIndex = side / 2U;

    const auto countAlongLine = [&](bool sweepRows) noexcept -> std::uint32_t {
        const auto readRawSample = [&](std::uint32_t cursor) noexcept -> double {
            const std::uint32_t row = sweepRows ? cursor : centerIndex;
            const std::uint32_t column = sweepRows ? centerIndex : cursor;
            return static_cast<double>(tile.elevationMeters[static_cast<std::size_t>(row) * side + column]);
        };
        const double firstValue = readRawSample(begin);
        const double lastValue = readRawSample(end - 1U);
        const double span = static_cast<double>(end - begin - 1U);
        const auto readSample = [&](std::uint32_t cursor) noexcept -> double {
            const double raw = readRawSample(cursor);
            if (!removeLinearTrend || !(span > 0.0)) {
                return raw;
            }
            const double fraction = static_cast<double>(cursor - begin) / span;
            return raw - (firstValue + fraction * (lastValue - firstValue));
        };
        int trend = 0;
        double referenceExtreme = readSample(begin);
        std::uint32_t extremaCount = 0U;
        for (std::uint32_t cursor = begin + 1U; cursor < end; ++cursor) {
            const double value = readSample(cursor);
            if (trend == 0) {
                if (value > referenceExtreme + prominenceThresholdMeters) {
                    trend = 1;
                    referenceExtreme = value;
                } else if (value < referenceExtreme - prominenceThresholdMeters) {
                    trend = -1;
                    referenceExtreme = value;
                }
            } else if (trend > 0) {
                if (value > referenceExtreme) {
                    referenceExtreme = value;
                } else if (value < referenceExtreme - prominenceThresholdMeters) {
                    ++extremaCount;
                    trend = -1;
                    referenceExtreme = value;
                }
            } else {
                if (value < referenceExtreme) {
                    referenceExtreme = value;
                } else if (value > referenceExtreme + prominenceThresholdMeters) {
                    ++extremaCount;
                    trend = 1;
                    referenceExtreme = value;
                }
            }
        }
        return extremaCount;
    };

    const std::uint32_t columnSweepExtrema = countAlongLine(false);
    return includeRowSweep ? std::max(countAlongLine(true), columnSweepExtrema) : columnSweepExtrema;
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
    const std::uint32_t convergentExtrema = countSignificantCrossSectionExtrema(tileConvergent, 20.0);
    const std::uint32_t divergentExtrema = countSignificantCrossSectionExtrema(tileDivergent, 20.0);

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
            const double offsetMeters = (static_cast<double>(column) - 32.0) * 256.0;
            const double normalized = offsetMeters / 1'800.0;
            const double envelope = std::exp(-0.5 * normalized * normalized);
            flux[static_cast<std::size_t>(row) * side + column] = {static_cast<float>(6.5e5 * normalized * envelope),
                                                                   0.0f, 0.0f};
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

    std::printf(
        "  [regional-cascade] steep-geology convergent(maxSlope=%.1f deg relief=%.0f m extrema=%u min=%.1f max=%.1f) "
        "divergent(maxSlope=%.1f deg relief=%.0f m extrema=%u min=%.1f max=%.1f) calmFlat=%d fluxMeanDrift=%.3e m\n",
        convergentStats.maximumSlopeDegrees, convergentStats.coreReliefMeters, convergentExtrema,
        tileConvergent.minimumElevationMeters, tileConvergent.maximumElevationMeters,
        divergentStats.maximumSlopeDegrees, divergentStats.coreReliefMeters, divergentExtrema,
        tileDivergent.minimumElevationMeters, tileDivergent.maximumElevationMeters,
        tileCalmPole.isTriviallyFlat ? 1 : 0, meanElevationDriftMeters);
    return convergentStats.maximumSlopeDegrees >= 20.0 && convergentStats.coreReliefMeters >= 250.0 &&
           convergentExtrema <= 3U && divergentStats.maximumSlopeDegrees >= 20.0 &&
           divergentStats.coreReliefMeters >= 250.0 && divergentExtrema <= 3U && tileCalmPole.isTriviallyFlat &&
           meanElevationDriftMeters < 1.0e-4;
}

[[nodiscard]] bool checkAntiCorrugationAndUniformFloodZeroMolehills() {
    constexpr double radiusMeters = 6.371e6;
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, 1.0);
    if (!grid || grid->totalCellCount == 0U) {
        return false;
    }
    const std::uint32_t cellCount = grid->totalCellCount;
    const auto buildSyntheticCrustal = [&]() {
        simulation::crustalSurface::CrustalSurfaceState state{};
        state.subdivisionLevel = 4U;
        state.mantleSubdivisionLevel = 2U;
        state.cellCount = cellCount;
        state.revision = 1U;
        state.planetRadiusMeters = radiusMeters;
        state.surfaceElevationMeters.assign(cellCount, 0.0f);
        state.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0f);
        state.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0f);
        state.plasticDamage.assign(cellCount, 0.0f);
        state.strainRateInvariantPerSecond.assign(cellCount, 0.0f);
        state.surfaceSkinTemperatureKelvin.assign(cellCount, 280.0f);
        state.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0f);
        state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0f);
        for (std::uint32_t layer = 0U; layer < simulation::crustalSurface::crustalStratigraphyLayerCount; ++layer) {
            state.layerThicknessMeters[layer].assign(cellCount, 4'500.0f);
            state.layerPrimarySpeciesKeys[layer].assign(cellCount, 0U);
            state.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
            state.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
        }
        return state;
    };

    const auto solveCenterTile = [&](const simulation::crustalSurface::CrustalSurfaceState& crustal,
                                     const core::Vector3Double& direction, core::WorkQueue& workerQueue) {
        const std::vector<double> elevations(crustal.surfaceElevationMeters.begin(),
                                             crustal.surfaceElevationMeters.end());
        const std::vector<double> temperatures(cellCount, 280.0);
        const std::vector<glm::vec3> albedos(cellCount, {0.32f, 0.29f, 0.26f});
        std::vector<CellStratigraphySummary> stratigraphy(cellCount);
        for (auto& cell : stratigraphy) {
            cell.upperLayerThicknessesMeters = {120.0f, 350.0f, 600.0f};
            cell.layerCompetence = {0.92f, 0.55f, 0.80f, 0.85f};
        }
        auto planetary = buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, temperatures, albedos, true,
                                                     elevations, crustal.plasticDamage, stratigraphy, true, 11U);
        planetary.crustalSurface = std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(crustal);
        const auto sourceView = makeRegionalCrustSourceView(planetary);
        const std::uint32_t stageAResolution = computeStageAGridResolution(radiusMeters);
        const auto faceTile =
            simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(direction, stageAResolution);
        const RegionalCrustTileKey key{.sourceRunIdentity = 1U,
                                       .faceIndex = faceTile.faceIndex,
                                       .stage = RegionalCrustTileStage::StageAMacro,
                                       .tileX = faceTile.tileX,
                                       .tileY = faceTile.tileY};
        return solveStageAMacroTile(sourceView, key, stageAResolution, &workerQueue);
    };

    core::WorkQueue workerQueue(4U);

    // 1. Uniform constant-damage convergent & divergent patches must produce ZERO periodic ripples (oscillations == 0).
    auto uniformCrustal = buildSyntheticCrustal();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const double latitude = std::asin(std::clamp(direction.coordinateY, -1.0, 1.0));
        uniformCrustal.plasticDamage[cellIndex] = 0.78f;
        uniformCrustal.strainRateInvariantPerSecond[cellIndex] = 3.5e-15f;
        // Uniform regional flood sheet across every cell must produce ZERO smooth molehills!
        uniformCrustal.emplacedSurfaceFluidThicknessMeters[cellIndex] = 450.0f;
        if (direction.coordinateX >= 0.0) {
            uniformCrustal.plateVelocityNorthMetersPerSecond[cellIndex] = static_cast<float>(-1.8e-8 * latitude);
        } else {
            uniformCrustal.plateVelocityNorthMetersPerSecond[cellIndex] = static_cast<float>(+1.8e-8 * latitude);
        }
    }
    const auto uniformConvergentTile = solveCenterTile(uniformCrustal, {1.0, 0.0, 0.0}, workerQueue);
    const auto uniformDivergentTile = solveCenterTile(uniformCrustal, {-1.0, 0.0, 0.0}, workerQueue);
    const auto uniformConvergentStats =
        measureTileCoreSlopeAndRelief(uniformConvergentTile, targetStageACellSpacingMeters);
    const auto uniformDivergentStats =
        measureTileCoreSlopeAndRelief(uniformDivergentTile, targetStageACellSpacingMeters);
    const std::uint32_t uniformConvergentOscillations =
        countSignificantCrossSectionExtrema(uniformConvergentTile, 0.25);
    const std::uint32_t uniformDivergentOscillations = countSignificantCrossSectionExtrema(uniformDivergentTile, 0.25);

    // 2. Real localized elevation ramp (zero convergence/divergence) sharpens into ONE crisp escarpment (no ripples).
    auto escarpmentCrustal = buildSyntheticCrustal();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const double latitude = std::asin(std::clamp(direction.coordinateY, -1.0, 1.0));
        escarpmentCrustal.plasticDamage[cellIndex] = 0.80f;
        escarpmentCrustal.strainRateInvariantPerSecond[cellIndex] = 3.5e-15f;
        escarpmentCrustal.surfaceElevationMeters[cellIndex] = static_cast<float>(750.0 * std::tanh(latitude / 0.075));
    }
    const auto escarpmentTile = solveCenterTile(escarpmentCrustal, {1.0, 0.0, 0.0}, workerQueue);
    const auto escarpmentStats = measureTileCoreSlopeAndRelief(escarpmentTile, targetStageACellSpacingMeters);
    const std::uint32_t escarpmentOscillations = countSignificantCrossSectionExtrema(escarpmentTile, 20.0);

    std::printf(
        "  [regional-cascade] anti-corrugation uniformConv(osc=%u relief=%.4f m) uniformDiv(osc=%u relief=%.4f m) "
        "escarpment(maxSlope=%.1f deg relief=%.0f m osc=%u)\n",
        uniformConvergentOscillations, uniformConvergentStats.coreReliefMeters, uniformDivergentOscillations,
        uniformDivergentStats.coreReliefMeters, escarpmentStats.maximumSlopeDegrees, escarpmentStats.coreReliefMeters,
        escarpmentOscillations);
    return uniformConvergentOscillations == 0U && uniformConvergentStats.coreReliefMeters < 1.0 &&
           uniformDivergentOscillations == 0U && uniformDivergentStats.coreReliefMeters < 1.0 &&
           escarpmentStats.maximumSlopeDegrees >= 20.0 && escarpmentStats.coreReliefMeters >= 250.0 &&
           escarpmentOscillations <= 2U;
}

[[nodiscard]] bool checkBackgroundWarmNonStarvationAndCacheVersion() {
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
    auto planetary = std::make_shared<PlanetarySurfaceRelief>(
        buildPlanetarySurfaceRelief(grid, radiusMeters, zeroElevations, uniformTemperatures, uniformAlbedos, true,
                                    zeroElevations, zeroDamages, emptyStratigraphy, true, 19U));
    const auto sourceView = makeRegionalCrustSourceView(*planetary);

    RegionalCrustCascadeCache cache{};
    const std::uint64_t initialVersion = cache.cacheVersion();
    const std::vector<RegionalCrustTileKey> requestedKeys{
        {.sourceRunIdentity = sourceView.sourceRunIdentity,
         .sourceMatterRevision = sourceView.sourceMatterRevision,
         .sourceCrustalSurfaceRevision = sourceView.sourceCrustalSurfaceRevision,
         .faceIndex = 0U,
         .stage = RegionalCrustTileStage::StageAMacro,
         .tileX = 72U,
         .tileY = 72U},
        {.sourceRunIdentity = sourceView.sourceRunIdentity,
         .sourceMatterRevision = sourceView.sourceMatterRevision,
         .sourceCrustalSurfaceRevision = sourceView.sourceCrustalSurfaceRevision,
         .faceIndex = 0U,
         .stage = RegionalCrustTileStage::StageAMacro,
         .tileX = 73U,
         .tileY = 72U},
        {.sourceRunIdentity = sourceView.sourceRunIdentity,
         .sourceMatterRevision = sourceView.sourceMatterRevision,
         .sourceCrustalSurfaceRevision = sourceView.sourceCrustalSurfaceRevision,
         .faceIndex = 0U,
         .stage = RegionalCrustTileStage::StageAMacro,
         .tileX = 74U,
         .tileY = 72U},
        {.sourceRunIdentity = sourceView.sourceRunIdentity,
         .sourceMatterRevision = sourceView.sourceMatterRevision,
         .sourceCrustalSurfaceRevision = sourceView.sourceCrustalSurfaceRevision,
         .faceIndex = 0U,
         .stage = RegionalCrustTileStage::StageAMacro,
         .tileX = 75U,
         .tileY = 72U},
    };

    // Repeated per-frame identical enqueue calls must never starve tiles #2..N.
    for (int frame = 0; frame < 16; ++frame) {
        cache.enqueueBackgroundWarm(planetary, sourceView, requestedKeys);
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }

    const auto deadline = std::chrono::steady_clock::now() + std::chrono::milliseconds(1'500);
    std::size_t cachedCount = 0U;
    while (std::chrono::steady_clock::now() < deadline) {
        cachedCount = 0U;
        for (const auto& key : requestedKeys) {
            if (cache.tryFindCachedTileBorrowed(sourceView, key.stage, key.faceIndex, key.tileX, key.tileY) !=
                nullptr) {
                ++cachedCount;
            }
        }
        if (cachedCount == requestedKeys.size()) {
            break;
        }
        cache.enqueueBackgroundWarm(planetary, sourceView, requestedKeys);
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }

    const std::uint64_t finalVersion = cache.cacheVersion();
    std::printf("  [regional-cascade] background-warm cached=%zu/%zu cacheVersion=%llu->%llu\n", cachedCount,
                requestedKeys.size(), static_cast<unsigned long long>(initialVersion),
                static_cast<unsigned long long>(finalVersion));
    return cachedCount == requestedKeys.size() && finalVersion >= initialVersion + requestedKeys.size();
}

[[nodiscard]] bool checkAuditThermalConduitAndMultiSpeciesColdFluid() {
    constexpr double radiusMeters = 6.371e6;
    constexpr double stefanBoltzmannConstant = 5.670374419e-8;
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, 1.0);
    if (!grid || grid->totalCellCount == 0U) {
        return false;
    }
    const std::uint32_t cellCount = grid->totalCellCount;
    const auto laws = simulation::thermodynamics::defaultComponentLaws();
    const auto speciesLookup = simulation::crustalSurface::buildSpeciesPropertyLookup(laws);
    const std::uint32_t capLayer = simulation::crustalSurface::surfaceCapLayerIndex;

    // 1. Thermal conduit continuity across 0.01 W/m^2, zero elevation/volume fabrication, and <= 1% discrete power
    //    conservation at small flux (0.0101 W/m^2) including half-cell shift.
    auto buildConduitCrustal = [&](float heatFluxWattsPerSquareMeter, std::uint32_t targetCell,
                                   bool shiftConduitSlightly) {
        simulation::crustalSurface::CrustalSurfaceState state{};
        state.subdivisionLevel = 4U;
        state.mantleSubdivisionLevel = 2U;
        state.cellCount = cellCount;
        state.revision = 1U;
        state.planetRadiusMeters = radiusMeters;
        state.surfaceElevationMeters.assign(cellCount, 120.0f);
        state.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0f);
        state.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0f);
        state.plasticDamage.assign(cellCount, 0.0f);
        state.strainRateInvariantPerSecond.assign(cellCount, 0.0f);
        state.surfaceSkinTemperatureKelvin.assign(cellCount, 280.0f);
        state.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0f);
        state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0f);
        for (std::uint32_t layer = 0U; layer < simulation::crustalSurface::crustalStratigraphyLayerCount; ++layer) {
            state.layerThicknessMeters[layer].assign(cellCount, 2'000.0f);
            state.layerPrimarySpeciesKeys[layer].assign(cellCount, static_cast<std::uint8_t>(laws.front().component));
            state.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
            state.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
        }
        state.surfaceFluidHeatFluxWattsPerSquareMeter[targetCell] = heatFluxWattsPerSquareMeter;
        state.emplacedSurfaceFluidThicknessMeters[targetCell] = 80.0f;
        if (shiftConduitSlightly) {
            const std::uint32_t neighbor = grid->cellNeighborIndices[targetCell][0U];
            if (neighbor < cellCount) {
                state.plasticDamage[neighbor] = 0.03f;
            }
        }
        return state;
    };

    const std::uint32_t targetCell = cellCount / 5U;
    const auto& cellDirection = grid->cellDirections[targetCell];
    const auto face = simulation::crustalImpacts::projectUnitDirectionToCubeSphereFace(cellDirection);
    const std::uint32_t stageBResolution = computeStageBGridResolution(radiusMeters);
    const std::uint32_t tileX =
        std::min(static_cast<std::uint32_t>(std::max(0.5 * (face.coordinateU + 1.0) * stageBResolution, 0.0)),
                 stageBResolution - 1U);
    const std::uint32_t tileY =
        std::min(static_cast<std::uint32_t>(std::max(0.5 * (face.coordinateV + 1.0) * stageBResolution, 0.0)),
                 stageBResolution - 1U);

    const auto evaluateThermalTile = [&](float heatFluxWattsPerSquareMeter, bool shiftConduit,
                                         double& peakTemperatureOut, double& powerRelativeErrorOut,
                                         std::vector<float>& elevationOut, std::vector<float>& fluidOut) {
        const auto crustal = buildConduitCrustal(heatFluxWattsPerSquareMeter, targetCell, shiftConduit);
        const std::vector<double> elevations(cellCount, 120.0);
        const std::vector<double> temperatures(cellCount, 280.0);
        const std::vector<glm::vec3> albedos(cellCount, {0.35f, 0.32f, 0.30f});
        const std::vector<CellStratigraphySummary> stratigraphy(cellCount);
        auto planetary = buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, temperatures, albedos, true,
                                                     elevations, crustal.plasticDamage, stratigraphy, true, 23U);
        planetary.crustalSurface = std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(crustal);
        const auto sourceView = makeRegionalCrustSourceView(planetary);

        RegionalCrustTile tile{};
        tile.key = {.sourceRunIdentity = 1U,
                    .faceIndex = face.faceIndex,
                    .stage = RegionalCrustTileStage::StageBMicro,
                    .tileX = tileX,
                    .tileY = tileY};
        tile.faceGridResolution = stageBResolution;
        tile.planetRadiusMeters = radiusMeters;
        tile.elevationMeters.assign(regionalTileTotalCellCount, 120.0f);
        tile.emplacedFluidThicknessMeters.assign(regionalTileTotalCellCount, 80.0f);

        const double coordinateStep =
            2.0 / (static_cast<double>(stageBResolution) * static_cast<double>(regionalTileCoreSideCells));
        const auto axisTangents = precomputeTileAxisTangents(tileX, tileY, stageBResolution);
        std::vector<core::Vector3Double> unitDirections(regionalTileTotalCellCount);
        std::vector<float> spacingU(regionalTileTotalCellCount, 16.0f);
        std::vector<float> spacingV(regionalTileTotalCellCount, 16.0f);
        const std::vector<float> principalAxisU(regionalTileTotalCellCount, 1.0f);
        const std::vector<float> principalAxisV(regionalTileTotalCellCount, 0.0f);
        for (std::uint32_t row = 0U; row < regionalTileTotalSideCells; ++row) {
            for (std::uint32_t column = 0U; column < regionalTileTotalSideCells; ++column) {
                const auto geometry = computeCubeSphereCellGeometryFromTangents(
                    face.faceIndex, axisTangents.tangentU[column], axisTangents.derivativeU[column],
                    axisTangents.tangentV[row], axisTangents.derivativeV[row], coordinateStep, radiusMeters);
                const std::size_t cellIndex = static_cast<std::size_t>(row) * regionalTileTotalSideCells + column;
                unitDirections[cellIndex] = geometry.unitDirection;
                spacingU[cellIndex] = static_cast<float>(geometry.spacingMetersU);
                spacingV[cellIndex] = static_cast<float>(geometry.spacingMetersV);
            }
        }
        const std::array<std::uint32_t, 1U> touched{targetCell};
        applyActiveFluidConduitLocalization(sourceView, unitDirections, touched, spacingU, spacingV, principalAxisU,
                                            principalAxisV, tile);
        elevationOut = tile.elevationMeters;
        fluidOut = tile.emplacedFluidThicknessMeters;

        peakTemperatureOut = 280.0;
        const auto thermalProperties =
            simulation::crustalSurface::computeLayerThermalProperties(crustal, speciesLookup, capLayer, targetCell);
        const double emissivity = std::clamp(thermalProperties.thermalEmissivity, 0.2, 1.0);
        const double ambientFourth = 280.0 * 280.0 * 280.0 * 280.0;
        double integratedExcessPowerWatts = 0.0;
        for (std::size_t index = 0U; index < tile.radiantTemperatureOverrideKelvin.size(); ++index) {
            const double temperature = static_cast<double>(tile.radiantTemperatureOverrideKelvin[index]);
            if (temperature > 280.0) {
                peakTemperatureOut = std::max(peakTemperatureOut, temperature);
                const double temperatureFourth = temperature * temperature * temperature * temperature;
                const double cellArea = static_cast<double>(spacingU[index]) * static_cast<double>(spacingV[index]);
                integratedExcessPowerWatts +=
                    emissivity * stefanBoltzmannConstant * std::max(temperatureFourth - ambientFourth, 0.0) * cellArea;
            }
        }
        const double targetPowerWatts = static_cast<double>(heatFluxWattsPerSquareMeter) * radiusMeters * radiusMeters *
                                        grid->cellSolidAnglesSteradians[targetCell];
        powerRelativeErrorOut = targetPowerWatts > 0.0
                                    ? std::abs(integratedExcessPowerWatts - targetPowerWatts) / targetPowerWatts
                                    : integratedExcessPowerWatts;
    };

    double peakZero = 0.0;
    double errorZero = 0.0;
    std::vector<float> elevationZero;
    std::vector<float> fluidZero;
    evaluateThermalTile(0.0f, false, peakZero, errorZero, elevationZero, fluidZero);

    double peakBelow = 0.0;
    double errorBelow = 0.0;
    std::vector<float> elevationBelow;
    std::vector<float> fluidBelow;
    evaluateThermalTile(0.0099999998f, false, peakBelow, errorBelow, elevationBelow, fluidBelow);

    double peakAbove = 0.0;
    double errorAbove = 0.0;
    std::vector<float> elevationAbove;
    std::vector<float> fluidAbove;
    evaluateThermalTile(0.0100000007f, false, peakAbove, errorAbove, elevationAbove, fluidAbove);

    double peakSmall = 0.0;
    double errorSmall = 0.0;
    std::vector<float> elevationSmall;
    std::vector<float> fluidSmall;
    evaluateThermalTile(0.0101f, false, peakSmall, errorSmall, elevationSmall, fluidSmall);

    double peakShifted = 0.0;
    double errorShifted = 0.0;
    std::vector<float> elevationShifted;
    std::vector<float> fluidShifted;
    evaluateThermalTile(0.0101f, true, peakShifted, errorShifted, elevationShifted, fluidShifted);

    double maximumElevationJumpMeters = 0.0;
    double maximumFluidDeltaMeters = 0.0;
    for (std::size_t index = 0U; index < regionalTileTotalCellCount; ++index) {
        maximumElevationJumpMeters = std::max(
            {maximumElevationJumpMeters,
             std::abs(static_cast<double>(elevationBelow[index]) - static_cast<double>(elevationZero[index])),
             std::abs(static_cast<double>(elevationAbove[index]) - static_cast<double>(elevationZero[index]))});
        maximumFluidDeltaMeters =
            std::max({maximumFluidDeltaMeters,
                      std::abs(static_cast<double>(fluidBelow[index]) - static_cast<double>(fluidZero[index])),
                      std::abs(static_cast<double>(fluidAbove[index]) - static_cast<double>(fluidZero[index]))});
    }
    const double temperatureJumpAcrossThresholdKelvin = std::abs(peakAbove - peakBelow);

    // 2. Full 3-species CSR inventory density & log-viscosity verification (vs top-2 display summary).
    simulation::crustalSurface::CrustalSurfaceState multiSpeciesCrustal{};
    multiSpeciesCrustal.subdivisionLevel = 4U;
    multiSpeciesCrustal.mantleSubdivisionLevel = 2U;
    multiSpeciesCrustal.cellCount = cellCount;
    multiSpeciesCrustal.revision = 2U;
    multiSpeciesCrustal.planetRadiusMeters = radiusMeters;
    multiSpeciesCrustal.surfaceElevationMeters.assign(cellCount, 0.0f);
    multiSpeciesCrustal.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0f);
    multiSpeciesCrustal.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0f);
    multiSpeciesCrustal.plasticDamage.assign(cellCount, 0.0f);
    multiSpeciesCrustal.strainRateInvariantPerSecond.assign(cellCount, 0.0f);
    multiSpeciesCrustal.surfaceSkinTemperatureKelvin.assign(cellCount, 280.0f);
    multiSpeciesCrustal.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0f);
    multiSpeciesCrustal.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0f);
    for (std::uint32_t layer = 0U; layer < simulation::crustalSurface::crustalStratigraphyLayerCount; ++layer) {
        multiSpeciesCrustal.layerThicknessMeters[layer].assign(cellCount, 1'000.0f);
        multiSpeciesCrustal.layerPrimarySpeciesKeys[layer].assign(cellCount,
                                                                  static_cast<std::uint8_t>(laws.front().component));
        multiSpeciesCrustal.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
        multiSpeciesCrustal.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
    }

    // Pick 3 distinct component laws with distinct liquid viscosities for a strict 3-species CSR test.
    std::vector<const simulation::thermodynamics::ComponentLaw*> distinctLaws;
    for (const auto& law : laws) {
        distinctLaws.push_back(&law);
    }
    std::sort(distinctLaws.begin(), distinctLaws.end(),
              [](const simulation::thermodynamics::ComponentLaw* left,
                 const simulation::thermodynamics::ComponentLaw* right) noexcept {
                  return left->equationOfState.liquidViscosityPascalSeconds <
                         right->equationOfState.liquidViscosityPascalSeconds;
              });
    const auto& speciesA = *distinctLaws.front();
    const auto& speciesB = *distinctLaws[distinctLaws.size() / 2U];
    const auto& speciesC = *distinctLaws.back();
    const std::array<simulation::crustalSurface::SpeciesThicknessContribution, 3U> contributions{{
        {.speciesKey = static_cast<std::uint8_t>(speciesA.component), .thicknessMeters = 500.0},
        {.speciesKey = static_cast<std::uint8_t>(speciesB.component), .thicknessMeters = 300.0},
        {.speciesKey = static_cast<std::uint8_t>(speciesC.component), .thicknessMeters = 200.0},
    }};
    simulation::crustalSurface::mixLayerMultiSpeciesComposition(multiSpeciesCrustal, capLayer, targetCell, 0.0,
                                                                contributions);
    const double expectedDensity = (500.0 * speciesA.equationOfState.referenceDensityKilogramsPerCubicMeter +
                                    300.0 * speciesB.equationOfState.referenceDensityKilogramsPerCubicMeter +
                                    200.0 * speciesC.equationOfState.referenceDensityKilogramsPerCubicMeter) /
                                   1'000.0;
    const double expectedViscosity =
        std::exp((500.0 * std::log(std::max(speciesA.equationOfState.liquidViscosityPascalSeconds, 1.0e-4)) +
                  300.0 * std::log(std::max(speciesB.equationOfState.liquidViscosityPascalSeconds, 1.0e-4)) +
                  200.0 * std::log(std::max(speciesC.equationOfState.liquidViscosityPascalSeconds, 1.0e-4))) /
                 1'000.0);

    RegionalCrustSourceView multiSourceView{};
    multiSourceView.surfaceGrid = grid.get();
    multiSourceView.crustalSurface = &multiSpeciesCrustal;
    multiSourceView.planetRadiusMeters = radiusMeters;
    const auto extractedMulti = readRegionalCrustSourceCell(multiSourceView, speciesLookup, targetCell);
    const double densityRelativeError =
        std::abs(static_cast<double>(extractedMulti.surfaceFluidDensityKilogramsPerCubicMeter) - expectedDensity) /
        expectedDensity;
    const double viscosityRelativeError =
        std::abs(static_cast<double>(extractedMulti.surfaceFluidViscosityPascalSeconds) - expectedViscosity) /
        expectedViscosity;

    // 3. Cold historical rock immobility: varying emplacedSurfaceFluidThicknessMeters on a cold cell (flux == 0,
    //    T = 280 K) must produce exact 0.000000 m change on BOTH Stage A and Stage B!
    auto buildColdTerrainCrustal = [&](float historicalFluidMeters) {
        simulation::crustalSurface::CrustalSurfaceState state = multiSpeciesCrustal;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double latitude = std::asin(std::clamp(grid->cellDirections[cellIndex].coordinateY, -1.0, 1.0));
            state.surfaceElevationMeters[cellIndex] = static_cast<float>(500.0 * std::sin(latitude));
            state.surfaceSkinTemperatureKelvin[cellIndex] = 280.0f;
            state.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex] = 0.0f;
            state.emplacedSurfaceFluidThicknessMeters[cellIndex] = 0.0f;
        }
        state.emplacedSurfaceFluidThicknessMeters[targetCell] = historicalFluidMeters;
        return state;
    };

    const auto solveColdPair = [&](float historicalFluidMeters, RegionalCrustTile& stageAOut,
                                   RegionalCrustTile& stageBOut) {
        const auto crustal = buildColdTerrainCrustal(historicalFluidMeters);
        const std::vector<double> elevations(crustal.surfaceElevationMeters.begin(),
                                             crustal.surfaceElevationMeters.end());
        const std::vector<double> temperatures(cellCount, 280.0);
        const std::vector<glm::vec3> albedos(cellCount, {0.35f, 0.32f, 0.30f});
        const std::vector<CellStratigraphySummary> stratigraphy(cellCount);
        auto planetary = buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, temperatures, albedos, true,
                                                     elevations, crustal.plasticDamage, stratigraphy, true, 29U);
        planetary.crustalSurface = std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(crustal);
        const auto sourceView = makeRegionalCrustSourceView(planetary);
        const std::uint32_t stageAResolution = computeStageAGridResolution(radiusMeters);
        const auto faceA =
            simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(cellDirection, stageAResolution);
        const auto faceB =
            simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(cellDirection, stageBResolution);
        const RegionalCrustTileKey keyA{.sourceRunIdentity = 1U,
                                        .faceIndex = faceA.faceIndex,
                                        .stage = RegionalCrustTileStage::StageAMacro,
                                        .tileX = faceA.tileX,
                                        .tileY = faceA.tileY};
        const RegionalCrustTileKey keyB{.sourceRunIdentity = 1U,
                                        .faceIndex = faceB.faceIndex,
                                        .stage = RegionalCrustTileStage::StageBMicro,
                                        .tileX = faceB.tileX,
                                        .tileY = faceB.tileY};
        stageAOut = solveStageAMacroTile(sourceView, keyA, stageAResolution, nullptr);
        stageBOut = solveStageBMicroTile(sourceView, stageAOut, keyB, stageBResolution, nullptr);
    };

    RegionalCrustTile coldStageA0{};
    RegionalCrustTile coldStageB0{};
    RegionalCrustTile coldStageA2500{};
    RegionalCrustTile coldStageB2500{};
    solveColdPair(0.0f, coldStageA0, coldStageB0);
    solveColdPair(2'500.0f, coldStageA2500, coldStageB2500);

    double maximumColdStageADeltaMeters = 0.0;
    double maximumColdStageBDeltaMeters = 0.0;
    for (std::size_t index = 0U; index < regionalTileTotalCellCount; ++index) {
        maximumColdStageADeltaMeters =
            std::max(maximumColdStageADeltaMeters, std::abs(static_cast<double>(coldStageA2500.elevationMeters[index]) -
                                                            static_cast<double>(coldStageA0.elevationMeters[index])));
        maximumColdStageBDeltaMeters =
            std::max(maximumColdStageBDeltaMeters, std::abs(static_cast<double>(coldStageB2500.elevationMeters[index]) -
                                                            static_cast<double>(coldStageB0.elevationMeters[index])));
    }

    std::printf("  [regional-cascade] audit-conduit elevJump=%.6f m fluidDelta=%.6f m tempJump=%.4f K "
                "powerErr(0.0101=%.3e shifted=%.3e)\n",
                maximumElevationJumpMeters, maximumFluidDeltaMeters, temperatureJumpAcrossThresholdKelvin, errorSmall,
                errorShifted);
    std::printf("  [regional-cascade] audit-species-cold densityErr=%.3e viscErr=%.3e coldDelta(A=%.9f m B=%.9f m)\n",
                densityRelativeError, viscosityRelativeError, maximumColdStageADeltaMeters,
                maximumColdStageBDeltaMeters);
    return maximumElevationJumpMeters < 1.0e-6 && maximumFluidDeltaMeters < 1.0e-6 &&
           temperatureJumpAcrossThresholdKelvin < 0.5 && errorSmall < 1.0e-6 && errorShifted < 1.0e-6 &&
           densityRelativeError < 0.01 && viscosityRelativeError < 0.01 && maximumColdStageADeltaMeters == 0.0 &&
           maximumColdStageBDeltaMeters == 0.0;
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

[[nodiscard]] bool checkZeroStampsCoolingCliffMountKareliaThermalSeamAndCrashFix() {
    const std::uint8_t basaltKey = static_cast<std::uint8_t>(simulation::thermodynamics::basaltComponent);
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, 1.0);
    if (!grid || grid->totalCellCount == 0U) {
        return false;
    }
    const std::uint32_t cellCount = grid->totalCellCount;
    const auto makeBasaltCrustal = [&](double radiusMeters) {
        simulation::crustalSurface::CrustalSurfaceState state{};
        state.subdivisionLevel = 4U;
        state.mantleSubdivisionLevel = 2U;
        state.cellCount = cellCount;
        state.revision = 1U;
        state.planetRadiusMeters = radiusMeters;
        state.surfaceElevationMeters.assign(cellCount, 0.0f);
        state.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0f);
        state.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0f);
        state.plasticDamage.assign(cellCount, 0.0f);
        state.strainRateInvariantPerSecond.assign(cellCount, 0.0f);
        state.surfaceSkinTemperatureKelvin.assign(cellCount, 284.0f);
        state.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0f);
        state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0f);
        for (std::uint32_t layer = 0U; layer < simulation::crustalSurface::crustalStratigraphyLayerCount; ++layer) {
            state.layerThicknessMeters[layer].assign(cellCount, 4'500.0f);
            state.layerPrimarySpeciesKeys[layer].assign(cellCount, basaltKey);
            state.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
            state.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
        }
        return state;
    };
    const auto makePlanetary = [&](const simulation::crustalSurface::CrustalSurfaceState& crustal, double radiusMeters,
                                   std::uint64_t revision) {
        const std::vector<double> elevations(crustal.surfaceElevationMeters.begin(),
                                             crustal.surfaceElevationMeters.end());
        const std::vector<double> temperatures(crustal.surfaceSkinTemperatureKelvin.begin(),
                                               crustal.surfaceSkinTemperatureKelvin.end());
        const std::vector<glm::vec3> albedos(cellCount, {0.10f, 0.10f, 0.10f});
        std::vector<CellStratigraphySummary> stratigraphy(cellCount);
        for (auto& cell : stratigraphy) {
            cell.upperLayerThicknessesMeters = {120.0f, 350.0f, 600.0f};
            cell.layerCompetence = {0.92f, 0.55f, 0.80f, 0.85f};
        }
        auto planetary = buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, temperatures, albedos, true,
                                                     elevations, crustal.plasticDamage, stratigraphy, true, revision);
        planetary.crustalSurface = std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(crustal);
        return planetary;
    };

    // 1. Zero analytical rectangular runway stamp: isolated molten excess on uniform flat rock stays flat (0.000 m).
    constexpr double earthRadiusMeters = 6.371e6;
    const std::uint32_t targetCell = cellCount / 5U;
    const auto& targetDirection = grid->cellDirections[targetCell];
    const std::uint32_t earthStageAResolution = computeStageAGridResolution(earthRadiusMeters);
    const std::uint32_t earthStageBResolution = computeStageBGridResolution(earthRadiusMeters);
    const auto targetFaceA =
        simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(targetDirection, earthStageAResolution);
    const RegionalCrustTileKey targetKeyA{.sourceRunIdentity = 1U,
                                          .faceIndex = targetFaceA.faceIndex,
                                          .stage = RegionalCrustTileStage::StageAMacro,
                                          .tileX = targetFaceA.tileX,
                                          .tileY = targetFaceA.tileY};
    auto flatMoltenCrustal = makeBasaltCrustal(earthRadiusMeters);
    flatMoltenCrustal.surfaceSkinTemperatureKelvin[targetCell] = 1'550.0f;
    flatMoltenCrustal.emplacedSurfaceFluidThicknessMeters[targetCell] = 500.0f;
    const auto flatMoltenPlanetary = makePlanetary(flatMoltenCrustal, earthRadiusMeters, 31U);
    const auto flatMoltenTileA = solveStageAMacroTile(makeRegionalCrustSourceView(flatMoltenPlanetary), targetKeyA,
                                                      earthStageAResolution, nullptr);
    const auto flatMoltenMeasurements = measureTileCoreSlopeAndRelief(flatMoltenTileA, targetStageACellSpacingMeters);

    // 2. Audit P1 cooling.log / zero.log cliff fix: cold rock (284 K) with 3,660 m historical fluid must have
    //    0.000000 m elevation change across heatFlux in {0, 1e-12, 1e-6, 0.5 W/m^2}, AND smooth solidus crossing.
    const auto targetFaceB =
        simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(targetDirection, earthStageBResolution);
    const RegionalCrustTileKey targetKeyB{.sourceRunIdentity = 1U,
                                          .faceIndex = targetFaceB.faceIndex,
                                          .stage = RegionalCrustTileStage::StageBMicro,
                                          .tileX = targetFaceB.tileX,
                                          .tileY = targetFaceB.tileY};
    const auto solveWithFluxAndSkin = [&](float heatFlux, float skinKelvin, RegionalCrustTile& tileAOut,
                                          RegionalCrustTile& tileBOut) {
        auto state = makeBasaltCrustal(earthRadiusMeters);
        for (std::uint32_t index = 0U; index < cellCount; ++index) {
            const double latitude = std::asin(std::clamp(grid->cellDirections[index].coordinateY, -1.0, 1.0));
            state.surfaceElevationMeters[index] = static_cast<float>(420.0 * std::sin(latitude));
            state.plasticDamage[index] = static_cast<float>(0.35 * std::exp(-latitude * latitude / 0.12));
        }
        state.surfaceSkinTemperatureKelvin[targetCell] = skinKelvin;
        state.emplacedSurfaceFluidThicknessMeters[targetCell] = 3'660.0f;
        state.surfaceFluidHeatFluxWattsPerSquareMeter[targetCell] = heatFlux;
        const auto planetary = makePlanetary(state, earthRadiusMeters, 37U);
        const auto sourceView = makeRegionalCrustSourceView(planetary);
        tileAOut = solveStageAMacroTile(sourceView, targetKeyA, earthStageAResolution, nullptr);
        tileBOut = solveStageBMicroTile(sourceView, tileAOut, targetKeyB, earthStageBResolution, nullptr);
    };
    RegionalCrustTile coldFluxZeroA{};
    RegionalCrustTile coldFluxZeroB{};
    solveWithFluxAndSkin(0.0f, 284.0f, coldFluxZeroA, coldFluxZeroB);
    double maximumCoolingFluxElevationDeltaMeters = 0.0;
    for (const float probeFlux : {1.0e-12f, 1.0e-6f, 0.5f}) {
        RegionalCrustTile probeA{};
        RegionalCrustTile probeB{};
        solveWithFluxAndSkin(probeFlux, 284.0f, probeA, probeB);
        for (std::size_t index = 0U; index < regionalTileTotalCellCount; ++index) {
            maximumCoolingFluxElevationDeltaMeters =
                std::max({maximumCoolingFluxElevationDeltaMeters,
                          std::abs(static_cast<double>(probeA.elevationMeters[index]) -
                                   static_cast<double>(coldFluxZeroA.elevationMeters[index])),
                          std::abs(static_cast<double>(probeB.elevationMeters[index]) -
                                   static_cast<double>(coldFluxZeroB.elevationMeters[index]))});
        }
    }
    RegionalCrustTile belowSolidusA{};
    RegionalCrustTile belowSolidusB{};
    RegionalCrustTile aboveSolidusA{};
    RegionalCrustTile aboveSolidusB{};
    solveWithFluxAndSkin(0.0f, 1'319.0f, belowSolidusA, belowSolidusB);
    solveWithFluxAndSkin(0.0f, 1'321.0f, aboveSolidusA, aboveSolidusB);
    double maximumSolidusStepMeters = 0.0;
    for (std::size_t index = 0U; index < regionalTileTotalCellCount; ++index) {
        maximumSolidusStepMeters =
            std::max(maximumSolidusStepMeters, std::abs(static_cast<double>(aboveSolidusA.elevationMeters[index]) -
                                                        static_cast<double>(belowSolidusA.elevationMeters[index])));
    }

    // 3. Sharp incandescent basalt thermal conduit (~1,400-1,550 K) + Stage B thermal seam continuity (< 0.5 K).
    //    Use L=7-equivalent cell spacing (radius 796.375 km on L=4 -> 55.8 km Voronoi spacing, 256 m Stage A, 16 m B).
    constexpr double l7EquivalentRadiusMeters = 796'375.0;
    const std::uint32_t l7StageAResolution = computeStageAGridResolution(l7EquivalentRadiusMeters);
    const std::uint32_t l7StageBResolution = computeStageBGridResolution(l7EquivalentRadiusMeters);
    auto thermalSeamCrustal = makeBasaltCrustal(l7EquivalentRadiusMeters);
    // Find a cell whose center lies near a Stage B vertical seam boundary (within 48 m) or measure across its tile
    // seam.
    std::uint32_t seamCell = 0U;
    double bestSeamDistanceU = 1.0e9;
    std::uint8_t seamFace = 0U;
    std::uint32_t seamTileBX = 1U;
    std::uint32_t seamTileBY = 1U;
    for (std::uint32_t index = 0U; index < cellCount; ++index) {
        const auto faceCoordinate =
            simulation::crustalImpacts::projectUnitDirectionToCubeSphereFace(grid->cellDirections[index]);
        const double scaledU = 0.5 * (faceCoordinate.coordinateU + 1.0) * static_cast<double>(l7StageBResolution);
        const double nearestTileBoundary = std::round(scaledU);
        const double boundaryDistance = std::abs(scaledU - nearestTileBoundary);
        const std::uint32_t tileX = static_cast<std::uint32_t>(
            std::clamp(nearestTileBoundary, 1.0, static_cast<double>(l7StageBResolution - 2U)));
        const std::uint32_t tileY = static_cast<std::uint32_t>(
            std::clamp(std::floor(0.5 * (faceCoordinate.coordinateV + 1.0) * static_cast<double>(l7StageBResolution)),
                       1.0, static_cast<double>(l7StageBResolution - 2U)));
        if (boundaryDistance < bestSeamDistanceU && std::abs(faceCoordinate.coordinateU) < 0.7 &&
            std::abs(faceCoordinate.coordinateV) < 0.7) {
            bestSeamDistanceU = boundaryDistance;
            seamCell = index;
            seamFace = faceCoordinate.faceIndex;
            seamTileBX = tileX;
            seamTileBY = tileY;
        }
    }
    for (std::uint32_t index = 0U; index < cellCount; ++index) {
        const double latitude = std::asin(std::clamp(grid->cellDirections[index].coordinateY, -1.0, 1.0));
        thermalSeamCrustal.surfaceElevationMeters[index] = static_cast<float>(280.0 * std::tanh(latitude / 0.12));
        thermalSeamCrustal.plasticDamage[index] = static_cast<float>(0.50 * std::exp(-latitude * latitude / 0.08));
        thermalSeamCrustal.strainRateInvariantPerSecond[index] = 1.2e-15f;
    }
    thermalSeamCrustal.surfaceFluidHeatFluxWattsPerSquareMeter[seamCell] = 0.35f;
    const auto thermalSeamPlanetary = makePlanetary(thermalSeamCrustal, l7EquivalentRadiusMeters, 41U);
    const auto thermalSeamSource = makeRegionalCrustSourceView(thermalSeamPlanetary);
    RegionalCrustCascadeCache thermalCache{};
    const auto leftStageBTile =
        thermalCache.acquireStageBTile(thermalSeamSource, seamFace, seamTileBX - 1U, seamTileBY);
    const auto rightStageBTile = thermalCache.acquireStageBTile(thermalSeamSource, seamFace, seamTileBX, seamTileBY);
    float peakIncandescentKelvin = 0.0f;
    for (const float temperature : leftStageBTile->radiantTemperatureOverrideKelvin) {
        peakIncandescentKelvin = std::max(peakIncandescentKelvin, temperature);
    }
    for (const float temperature : rightStageBTile->radiantTemperatureOverrideKelvin) {
        peakIncandescentKelvin = std::max(peakIncandescentKelvin, temperature);
    }
    const double seamBoundaryU = -1.0 + 2.0 * static_cast<double>(seamTileBX) / static_cast<double>(l7StageBResolution);
    const double microEpsilon = 1.0e-10;
    double maximumThermalSeamJumpKelvin = 0.0;
    for (int slot = 0; slot < 64; ++slot) {
        const double fraction = (static_cast<double>(slot) + 0.5) / 64.0;
        const double sampleV =
            -1.0 + 2.0 * (static_cast<double>(seamTileBY) + fraction) / static_cast<double>(l7StageBResolution);
        const auto leftSample = sampleRegionalCrustTile(*leftStageBTile, seamBoundaryU - microEpsilon, sampleV);
        const auto rightSample = sampleRegionalCrustTile(*rightStageBTile, seamBoundaryU + microEpsilon, sampleV);
        maximumThermalSeamJumpKelvin = std::max(
            maximumThermalSeamJumpKelvin, std::abs(static_cast<double>(leftSample.radiantTemperatureOverrideKelvin) -
                                                   static_cast<double>(rightSample.radiantTemperatureOverrideKelvin)));
    }

    // 4. Step-47 Mount Karelia dry-planet permanent escarpment: L=7 340 m drop across 55 km, cooled strainRate
    //    1.0e-15 s^-1, plasticDamage 0.06 -> Stage A >= 22 deg (osc <= 2), Stage B >= 28 deg!
    auto kareliaCrustal = makeBasaltCrustal(l7EquivalentRadiusMeters);
    for (std::uint32_t index = 0U; index < cellCount; ++index) {
        const auto& direction = grid->cellDirections[index];
        const double latitude = std::asin(std::clamp(direction.coordinateY, -1.0, 1.0));
        const double stepProfile = 0.5 * (1.0 + std::tanh(latitude / 0.070));
        kareliaCrustal.surfaceElevationMeters[index] = static_cast<float>(175.0 + 340.0 * stepProfile);
        kareliaCrustal.layerThicknessMeters[1U][index] = static_cast<float>(4'500.0 + 2'100.0 * stepProfile);
        kareliaCrustal.plasticDamage[index] = 0.06f;
        kareliaCrustal.strainRateInvariantPerSecond[index] = 1.0e-15f;
    }
    const auto kareliaPlanetary = makePlanetary(kareliaCrustal, l7EquivalentRadiusMeters, 47U);
    const auto kareliaSource = makeRegionalCrustSourceView(kareliaPlanetary);
    const core::Vector3Double kareliaDirection{1.0, 0.0, 0.0};
    const auto kareliaFaceA =
        simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(kareliaDirection, l7StageAResolution);
    const auto kareliaFaceB =
        simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(kareliaDirection, l7StageBResolution);
    const RegionalCrustTileKey kareliaKeyA{.sourceRunIdentity = 1U,
                                           .faceIndex = kareliaFaceA.faceIndex,
                                           .stage = RegionalCrustTileStage::StageAMacro,
                                           .tileX = kareliaFaceA.tileX,
                                           .tileY = kareliaFaceA.tileY};
    const RegionalCrustTileKey kareliaKeyB{.sourceRunIdentity = 1U,
                                           .faceIndex = kareliaFaceB.faceIndex,
                                           .stage = RegionalCrustTileStage::StageBMicro,
                                           .tileX = kareliaFaceB.tileX,
                                           .tileY = kareliaFaceB.tileY};
    core::WorkQueue workerQueue(4U);
    const auto kareliaTileA = solveStageAMacroTile(kareliaSource, kareliaKeyA, l7StageAResolution, &workerQueue);
    const auto kareliaTileB =
        solveStageBMicroTile(kareliaSource, kareliaTileA, kareliaKeyB, l7StageBResolution, &workerQueue);
    const auto kareliaMeasurementsA = measureTileCoreSlopeAndRelief(kareliaTileA, targetStageACellSpacingMeters);
    const auto kareliaMeasurementsB = measureTileCoreSlopeAndRelief(kareliaTileB, targetStageBCellSpacingMeters);
    // Measure detrended extrema strictly across the north-south escarpment normal (zero periodic ripples).
    const std::uint32_t kareliaExtrema = countSignificantCrossSectionExtrema(kareliaTileA, 20.0, false, true);

    // 5. P0 live crash regression: owner PlanetarySurfaceRelief dropped while background warm is active/queued must
    //    NEVER leak via reference cycle or self-join SIGABRT on backgroundWorker_.
    bool ownerExpiredWithoutCrash = false;
    {
        auto ownedPlanetary =
            std::make_shared<PlanetarySurfaceRelief>(makePlanetary(kareliaCrustal, l7EquivalentRadiusMeters, 53U));
        std::weak_ptr<PlanetarySurfaceRelief> weakOwner = ownedPlanetary;
        const auto ownedSource = makeRegionalCrustSourceView(*ownedPlanetary);
        std::vector<RegionalCrustTileKey> warmBatch;
        for (std::uint32_t offset = 0U; offset < 6U; ++offset) {
            warmBatch.push_back(RegionalCrustTileKey{
                .sourceRunIdentity = ownedSource.sourceRunIdentity,
                .sourceMatterRevision = ownedSource.sourceMatterRevision,
                .sourceCrustalSurfaceRevision = ownedSource.sourceCrustalSurfaceRevision,
                .faceIndex = kareliaFaceA.faceIndex,
                .stage = RegionalCrustTileStage::StageAMacro,
                .tileX = (kareliaFaceA.tileX + offset) % l7StageAResolution,
                .tileY = kareliaFaceA.tileY,
            });
        }
        ownedPlanetary->regionalCascadeCache->enqueueBackgroundWarm(ownedPlanetary, ownedSource, warmBatch);
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
        ownedPlanetary.reset();
        ownerExpiredWithoutCrash = weakOwner.expired();
    }

    std::printf(
        "  [regional-cascade] 4G-4d flatMoltenRelief=%.6f m | coolingCliff=%.9f m solidusStep=%.4f m | "
        "incandescent(peak=%.1f K seamJump=%.4f K) | karelia(A=%.1f deg B=%.1f deg osc=%u) | warmDropNoCycle=%d\n",
        flatMoltenMeasurements.coreReliefMeters, maximumCoolingFluxElevationDeltaMeters, maximumSolidusStepMeters,
        peakIncandescentKelvin, maximumThermalSeamJumpKelvin, kareliaMeasurementsA.maximumSlopeDegrees,
        kareliaMeasurementsB.maximumSlopeDegrees, kareliaExtrema, ownerExpiredWithoutCrash ? 1 : 0);
    return flatMoltenMeasurements.coreReliefMeters < 1.0e-4 && maximumCoolingFluxElevationDeltaMeters == 0.0 &&
           maximumSolidusStepMeters < 1.0 && peakIncandescentKelvin >= 1'380.0f && maximumThermalSeamJumpKelvin < 0.5 &&
           kareliaMeasurementsA.maximumSlopeDegrees >= 22.0 && kareliaMeasurementsB.maximumSlopeDegrees >= 28.0 &&
           kareliaExtrema <= 2U && ownerExpiredWithoutCrash;
}

[[nodiscard]] bool checkSeed42Step2HotMagmaOceanTimingAndCorrectness() {
    planetRun::PlanetRun run{};
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 4U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 2U;
    configuration.mixingAmplitude = 0.05;
    if (!run.start(configuration)) {
        return false;
    }
    std::shared_ptr<const planetRun::Snapshot> step2Snapshot;
    for (int iteration = 0; iteration < 18'000; ++iteration) {
        const auto status = run.read();
        if (status.phase == planetRun::Phase::paused && status.snapshot && status.snapshot->sample) {
            step2Snapshot = status.snapshot;
            break;
        }
        if (status.phase == planetRun::Phase::failed) {
            std::fprintf(stderr, "[regional-cascade] Failed building Seed 42 Step 2 snapshot: %s\n",
                         status.error.c_str());
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    if (!step2Snapshot) {
        return false;
    }

    const auto relief = prepareSurfaceRelief(*step2Snapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid) {
        return false;
    }
    const auto& planetary = *relief->planetaryCells;
    const auto& grid = *planetary.grid;
    const auto sourceView = makeRegionalCrustSourceView(planetary);
    const std::uint32_t stageAResolution = computeStageAGridResolution(planetary.referenceRadiusMeters);
    const std::uint32_t stageBResolution = computeStageBGridResolution(planetary.referenceRadiusMeters);

    std::size_t hotCellCount = 0U;
    std::uint32_t hottestCellIndex = 0U;
    double highestHotScore = -1.0;
    float probedHeatFlux = 0.0f;
    float probedSkinKelvin = 0.0f;
    float probedFluidMeters = 0.0f;
    if (step2Snapshot->crustalSurface) {
        const auto& crustal = *step2Snapshot->crustalSurface;
        for (std::uint32_t cellIndex = 0U; cellIndex < crustal.cellCount; ++cellIndex) {
            const float heatFlux = crustal.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex];
            const float fluidMeters = crustal.emplacedSurfaceFluidThicknessMeters[cellIndex];
            const float skinKelvin = crustal.surfaceSkinTemperatureKelvin[cellIndex];
            if (std::isfinite(heatFlux) && heatFlux > 0.0f) {
                ++hotCellCount;
            }
            const double score = (std::isfinite(heatFlux) ? static_cast<double>(heatFlux) : 0.0) +
                                 0.01 * (std::isfinite(fluidMeters) ? static_cast<double>(fluidMeters) : 0.0);
            if (score > highestHotScore) {
                highestHotScore = score;
                hottestCellIndex = cellIndex;
                probedHeatFlux = heatFlux;
                probedSkinKelvin = skinKelvin;
                probedFluidMeters = fluidMeters;
            }
        }
    }

    const core::Vector3Double probeDirection = grid.cellDirections[hottestCellIndex];
    const auto faceTileA =
        simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(probeDirection, stageAResolution);
    const std::uint32_t tileAX = std::clamp(faceTileA.tileX, 1U, stageAResolution - 2U);
    const std::uint32_t tileAY = std::clamp(faceTileA.tileY, 1U, stageAResolution - 2U);
    const std::uint32_t tileBX = tileAX * stageBSubdivisionsPerStageA + 8U;
    const std::uint32_t tileBY = tileAY * stageBSubdivisionsPerStageA + 8U;

    const RegionalCrustTileKey keyA{
        .sourceRunIdentity = sourceView.sourceRunIdentity,
        .sourceMatterRevision = sourceView.sourceMatterRevision,
        .sourceCrustalSurfaceRevision = sourceView.sourceCrustalSurfaceRevision,
        .faceIndex = faceTileA.faceIndex,
        .stage = RegionalCrustTileStage::StageAMacro,
        .tileX = tileAX,
        .tileY = tileAY,
    };
    const RegionalCrustTileKey keyB{
        .sourceRunIdentity = sourceView.sourceRunIdentity,
        .sourceMatterRevision = sourceView.sourceMatterRevision,
        .sourceCrustalSurfaceRevision = sourceView.sourceCrustalSurfaceRevision,
        .faceIndex = faceTileA.faceIndex,
        .stage = RegionalCrustTileStage::StageBMicro,
        .tileX = tileBX,
        .tileY = tileBY,
    };

    core::WorkQueue workerQueue(4U);
    const auto startA = std::chrono::steady_clock::now();
    const auto tileA4T = solveStageAMacroTile(sourceView, keyA, stageAResolution, &workerQueue);
    const double coldStageAMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startA).count();

    const auto startB = std::chrono::steady_clock::now();
    const auto tileB4T = solveStageBMicroTile(sourceView, tileA4T, keyB, stageBResolution, &workerQueue);
    const double coldStageBMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startB).count();

    const auto tileA1T = solveStageAMacroTile(sourceView, keyA, stageAResolution, nullptr);
    const auto tileB1T = solveStageBMicroTile(sourceView, tileA1T, keyB, stageBResolution, nullptr);

    bool allFiniteAndDeterministic = tileA4T.elevationMeters.size() == regionalTileTotalCellCount &&
                                     tileB4T.elevationMeters.size() == regionalTileTotalCellCount &&
                                     tileA1T.elevationMeters.size() == regionalTileTotalCellCount &&
                                     tileB1T.elevationMeters.size() == regionalTileTotalCellCount;
    if (allFiniteAndDeterministic) {
        for (std::size_t cellIndex = 0U; cellIndex < regionalTileTotalCellCount; ++cellIndex) {
            if (!std::isfinite(tileA4T.elevationMeters[cellIndex]) ||
                !std::isfinite(tileB4T.elevationMeters[cellIndex]) ||
                std::bit_cast<std::uint32_t>(tileA1T.elevationMeters[cellIndex]) !=
                    std::bit_cast<std::uint32_t>(tileA4T.elevationMeters[cellIndex]) ||
                std::bit_cast<std::uint32_t>(tileB1T.elevationMeters[cellIndex]) !=
                    std::bit_cast<std::uint32_t>(tileB4T.elevationMeters[cellIndex])) {
                allFiniteAndDeterministic = false;
                break;
            }
        }
    }

    std::printf("  [regional-cascade] seed42-step2-magma-ocean hotCells=%zu probe(flux=%.1f W/m^2 skin=%.1f K "
                "fluid=%.1f m) coldStageA=%.2f ms coldStageB=%.2f ms finite1T==4T=%d\n",
                hotCellCount, probedHeatFlux, probedSkinKelvin, probedFluidMeters, coldStageAMilliseconds,
                coldStageBMilliseconds, allFiniteAndDeterministic ? 1 : 0);

    // Dense L=7-equivalent (~55.8 km Voronoi spacing) 100%-hot magma ocean stress check covering BOTH global molten
    // bypass (idealAreaFraction >= 0.85) and wide cooling-ocean conduits (idealAreaFraction ~ 0.35) + excess fluid.
    constexpr double l7EquivalentRadiusMeters = 796'375.0;
    const auto denseGrid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, 1.0);
    if (!denseGrid || denseGrid->totalCellCount == 0U) {
        return false;
    }
    const std::uint32_t denseCellCount = denseGrid->totalCellCount;
    const std::uint8_t basaltKey = static_cast<std::uint8_t>(simulation::thermodynamics::basaltComponent);
    const auto measureDenseMagmaOceanCase = [&](float heatFluxWattsPerSquareMeter, double& stageAMillisecondsOut,
                                                double& stageBMillisecondsOut, bool& deterministicOut) {
        simulation::crustalSurface::CrustalSurfaceState state{};
        state.subdivisionLevel = 4U;
        state.mantleSubdivisionLevel = 2U;
        state.cellCount = denseCellCount;
        state.revision = 61U;
        state.planetRadiusMeters = l7EquivalentRadiusMeters;
        state.surfaceElevationMeters.resize(denseCellCount);
        state.plateVelocityEastMetersPerSecond.assign(denseCellCount, 0.0f);
        state.plateVelocityNorthMetersPerSecond.assign(denseCellCount, 0.0f);
        state.plasticDamage.resize(denseCellCount);
        state.strainRateInvariantPerSecond.assign(denseCellCount, 1.0e-15f);
        state.surfaceSkinTemperatureKelvin.assign(denseCellCount, 1'420.0f);
        state.emplacedSurfaceFluidThicknessMeters.resize(denseCellCount);
        state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(denseCellCount, heatFluxWattsPerSquareMeter);
        for (std::uint32_t layer = 0U; layer < simulation::crustalSurface::crustalStratigraphyLayerCount; ++layer) {
            state.layerThicknessMeters[layer].assign(denseCellCount, 4'500.0f);
            state.layerPrimarySpeciesKeys[layer].assign(denseCellCount, basaltKey);
            state.layerSecondarySpeciesKeys[layer].assign(denseCellCount, 0U);
            state.layerSecondaryFractionBytes[layer].assign(denseCellCount, 0U);
        }
        for (std::uint32_t index = 0U; index < denseCellCount; ++index) {
            const auto& direction = denseGrid->cellDirections[index];
            const double latitude = std::asin(std::clamp(direction.coordinateY, -1.0, 1.0));
            state.surfaceElevationMeters[index] = static_cast<float>(220.0 * std::sin(3.0 * latitude));
            state.plasticDamage[index] = static_cast<float>(0.35 + 0.35 * std::cos(2.0 * latitude));
            state.emplacedSurfaceFluidThicknessMeters[index] =
                static_cast<float>(120.0 + 180.0 * static_cast<double>((index * 17U) % 7U) / 6.0);
        }
        const std::vector<double> elevations(state.surfaceElevationMeters.begin(), state.surfaceElevationMeters.end());
        const std::vector<double> temperatures(state.surfaceSkinTemperatureKelvin.begin(),
                                               state.surfaceSkinTemperatureKelvin.end());
        const std::vector<glm::vec3> albedos(denseCellCount, {0.10f, 0.10f, 0.10f});
        const std::vector<CellStratigraphySummary> stratigraphy(denseCellCount);
        auto densePlanetary =
            buildPlanetarySurfaceRelief(denseGrid, l7EquivalentRadiusMeters, elevations, temperatures, albedos, true,
                                        elevations, state.plasticDamage, stratigraphy, true, 61U);
        densePlanetary.crustalSurface = std::make_shared<const simulation::crustalSurface::CrustalSurfaceState>(state);
        const auto denseSourceView = makeRegionalCrustSourceView(densePlanetary);
        const std::uint32_t denseStageAResolution = computeStageAGridResolution(l7EquivalentRadiusMeters);
        const std::uint32_t denseStageBResolution = computeStageBGridResolution(l7EquivalentRadiusMeters);
        const auto denseFaceA = simulation::crustalImpacts::projectUnitDirectionToCubeSphereTile(
            core::Vector3Double{1.0, 0.0, 0.0}, denseStageAResolution);
        const std::uint32_t denseTileAX = std::clamp(denseFaceA.tileX, 1U, denseStageAResolution - 2U);
        const std::uint32_t denseTileAY = std::clamp(denseFaceA.tileY, 1U, denseStageAResolution - 2U);
        const RegionalCrustTileKey denseKeyA{.sourceRunIdentity = denseSourceView.sourceRunIdentity,
                                             .sourceMatterRevision = denseSourceView.sourceMatterRevision,
                                             .sourceCrustalSurfaceRevision =
                                                 denseSourceView.sourceCrustalSurfaceRevision,
                                             .faceIndex = denseFaceA.faceIndex,
                                             .stage = RegionalCrustTileStage::StageAMacro,
                                             .tileX = denseTileAX,
                                             .tileY = denseTileAY};
        const RegionalCrustTileKey denseKeyB{.sourceRunIdentity = denseSourceView.sourceRunIdentity,
                                             .sourceMatterRevision = denseSourceView.sourceMatterRevision,
                                             .sourceCrustalSurfaceRevision =
                                                 denseSourceView.sourceCrustalSurfaceRevision,
                                             .faceIndex = denseFaceA.faceIndex,
                                             .stage = RegionalCrustTileStage::StageBMicro,
                                             .tileX = denseTileAX * stageBSubdivisionsPerStageA + 8U,
                                             .tileY = denseTileAY * stageBSubdivisionsPerStageA + 8U};
        const auto denseStartA = std::chrono::steady_clock::now();
        const auto denseTileA4T = solveStageAMacroTile(denseSourceView, denseKeyA, denseStageAResolution, &workerQueue);
        stageAMillisecondsOut =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - denseStartA).count();
        const auto denseStartB = std::chrono::steady_clock::now();
        const auto denseTileB4T =
            solveStageBMicroTile(denseSourceView, denseTileA4T, denseKeyB, denseStageBResolution, &workerQueue);
        stageBMillisecondsOut =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - denseStartB).count();
        const auto denseTileA1T = solveStageAMacroTile(denseSourceView, denseKeyA, denseStageAResolution, nullptr);
        deterministicOut = denseTileA4T.elevationMeters.size() == regionalTileTotalCellCount &&
                           denseTileB4T.elevationMeters.size() == regionalTileTotalCellCount;
        if (deterministicOut) {
            for (std::size_t cellIndex = 0U; cellIndex < regionalTileTotalCellCount; ++cellIndex) {
                if (!std::isfinite(denseTileA4T.elevationMeters[cellIndex]) ||
                    !std::isfinite(denseTileB4T.elevationMeters[cellIndex]) ||
                    std::bit_cast<std::uint32_t>(denseTileA1T.elevationMeters[cellIndex]) !=
                        std::bit_cast<std::uint32_t>(denseTileA4T.elevationMeters[cellIndex])) {
                    deterministicOut = false;
                    break;
                }
            }
        }
    };

    double globalMagmaStageAMilliseconds = 0.0;
    double globalMagmaStageBMilliseconds = 0.0;
    bool globalMagmaDeterministic = false;
    measureDenseMagmaOceanCase(180'000.0f, globalMagmaStageAMilliseconds, globalMagmaStageBMilliseconds,
                               globalMagmaDeterministic);

    double transitionMagmaStageAMilliseconds = 0.0;
    double transitionMagmaStageBMilliseconds = 0.0;
    bool transitionMagmaDeterministic = false;
    measureDenseMagmaOceanCase(20'000.0f, transitionMagmaStageAMilliseconds, transitionMagmaStageBMilliseconds,
                               transitionMagmaDeterministic);

    std::printf("  [regional-cascade] dense-l7-magma-ocean global(A=%.2f ms B=%.2f ms det=%d) "
                "transition(A=%.2f ms B=%.2f ms det=%d)\n",
                globalMagmaStageAMilliseconds, globalMagmaStageBMilliseconds, globalMagmaDeterministic ? 1 : 0,
                transitionMagmaStageAMilliseconds, transitionMagmaStageBMilliseconds,
                transitionMagmaDeterministic ? 1 : 0);

    return allFiniteAndDeterministic && hotCellCount > 0U && coldStageAMilliseconds <= 80.0 &&
           coldStageBMilliseconds <= 60.0 && globalMagmaDeterministic && globalMagmaStageAMilliseconds <= 80.0 &&
           globalMagmaStageBMilliseconds <= 60.0 && transitionMagmaDeterministic &&
           transitionMagmaStageAMilliseconds <= 80.0 && transitionMagmaStageBMilliseconds <= 60.0;
}

} // namespace

bool checkRegionalCrustCascade() {
    const bool flatZero = checkFlatSphereZeroPerturbation();
    const bool massConserved = checkStrictRoeringMassConservation();
    const bool steepGeology = checkStageAConvergentRidgeAndDivergentRiftGeology();
    const bool antiCorrugation = checkAntiCorrugationAndUniformFloodZeroMolehills();
    const bool fluidEdifice = checkConservedVolumeFluidEdificeAndViscosityContrast();
    const bool backgroundWarm = checkBackgroundWarmNonStarvationAndCacheVersion();
    const bool auditFixes = checkAuditThermalConduitAndMultiSpeciesColdFluid();
    const bool phase4g4dChecks = checkZeroStampsCoolingCliffMountKareliaThermalSeamAndCrashFix();
    const bool step2HotMagmaOcean = checkSeed42Step2HotMagmaOceanTimingAndCorrectness();
    const auto evolved15Myr = acquireSharedSeed42EvolvedSnapshot();
    if (!evolved15Myr) {
        std::fprintf(stderr, "[regional-cascade] Failed building 15 Myr snapshot.\n");
        return false;
    }
    printSeed42PlateAndSteepReliefDiagnostics(*evolved15Myr);
    const bool faultRegimeInvariant = checkFaultRegimeInvariance(*evolved15Myr);
    const bool seamsAndUnity = checkSeamsDeterminismTimingsAndUnity(*evolved15Myr);
    const bool conduitAndPoi = checkActiveConduitStefanBoltzmannAndPoiCoherence(*evolved15Myr);
    return flatZero && massConserved && steepGeology && antiCorrugation && fluidEdifice && backgroundWarm &&
           auditFixes && phase4g4dChecks && step2HotMagmaOcean && faultRegimeInvariant && seamsAndUnity &&
           conduitAndPoi;
}

} // namespace derivean::engine::test
