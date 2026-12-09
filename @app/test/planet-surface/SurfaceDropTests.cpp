#include "GpuContractTests.hpp"

#include "planet-surface-drop/constant/SurfaceDropFixture.hpp"
#include "planet-surface-drop/fn/AdvanceSurfaceDropTrial.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "surface-drop-mesh/fn/BuildSurfaceDropFaces.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

bool verifySurfaceDrop() {
    using namespace engine::surfaceExplorer;
    constexpr double radius = simulation::postImpact::surfaceRadiusMeters;
    constexpr double testGravity = 8.0;
    constexpr double impactSeconds = 0.125; // sqrt(2 * 1/16 m / 8 m/s²)
    const auto reference = makeSurfaceVoxelColumn(0.0, radius);
    SurfaceRelief relief{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, snapSurfaceFootprintWidthCells(200.0), reference, {}};
    relief.columns.fill(reference);
    SurfaceDropTrial trial;
    startSurfaceDropTrial(trial, testGravity);
    placeSurfaceDropTrial(trial, relief);
    if (trial.falling || relief.dropPlacement) return false;
    trial.siteFractureAgeSeconds = 10.0 * 86400.0;
    placeSurfaceDropTrial(trial, relief);
    if (!relief.dropPlacement) return false;
    const auto cell = relief.dropPlacement->fallingCell;
    const auto [anchorBefore, blockBefore] = buildSurfaceDropBoxes(*relief.dropPlacement, 0.0);
    const auto blockCenter = readSurfaceVoxelCellCenterMeters(cell);
    const auto anchorCenter = readSurfaceVoxelCellCenterMeters(cell - glm::ivec2{1, 0});
    const auto sampleElevation = [&](glm::dvec2 footprint) {
        return sampleSurfaceReliefElevationMeters(relief, {footprint.x / radius, 1.0, footprint.y / radius}, radius);
    };
    const auto stepWest = [&]() {
        SurfaceExplorer explorer;
        explorer.chartMeters = blockCenter + glm::dvec2{surfaceDropVoxelWidthMeters, 0.0};
        explorer.yawRadians = 0.0;
        explorer.pitchRadians = 0.0;
        advanceSurfaceExplorer(explorer, {.lateral = -1.0}, radius, testGravity, 100000.0,
            surfaceDropVoxelWidthMeters / walkMetersPerSecond, &relief);
        return readSurfaceExplorerGroundElevationMeters(explorer, radius, &relief);
    };
    std::array<render::world::SurfaceVoxelFace, render::world::maximumSurfaceDropFaces> faces{};
    const bool ledgeHeld = blockBefore.lowerElevationMeters == surfaceDropClearanceMeters &&
        blockBefore.upperElevationMeters == 2.0 * surfaceDropClearanceMeters &&
        sampleElevation(blockCenter) == blockBefore.upperElevationMeters && stepWest() == 0.0 &&
        render::world::buildSurfaceDropFaces(relief, faces) == 11 && faces[10].elevationsAndMaterial.z == -2.0f;
    startSurfaceDropTrial(trial, testGravity);
    if (!advanceSurfaceDropTrial(trial, impactSeconds / 2.0, testGravity)) return false;
    placeSurfaceDropTrial(trial, relief);
    const double weight = surfaceDropVoxelMassKilograms * testGravity;
    const double initialPotential = weight * surfaceDropClearanceMeters;
    const double midfallEnergy = weight * trial.fall.clearanceMeters +
        0.5 * surfaceDropVoxelMassKilograms * trial.fall.downwardSpeedMetersPerSecond * trial.fall.downwardSpeedMetersPerSecond;
    const bool fallOnGrid = trial.falling && !trial.fall.landed && trial.fall.impactHeatJoules == 0.0 &&
        trial.fall.clearanceMeters == 0.75 * surfaceDropClearanceMeters && trial.fall.downwardSpeedMetersPerSecond == 0.5 &&
        std::abs(midfallEnergy - initialPotential) < 1e-12 && relief.dropPlacement->blockBaseLayer == 1;
    if (!advanceSurfaceDropTrial(trial, impactSeconds / 2.0, testGravity)) return false;
    placeSurfaceDropTrial(trial, relief);
    const auto [anchorAfter, blockAfter] = buildSurfaceDropBoxes(*relief.dropPlacement, 0.0);
    const bool landedOnGround = !trial.falling && trial.fall.landed && trial.fall.downwardSpeedMetersPerSecond == 0.0 &&
        blockAfter.lowerElevationMeters == 0.0 && blockAfter.upperElevationMeters == surfaceDropClearanceMeters &&
        blockAfter.minimumMeters == blockBefore.minimumMeters && blockAfter.maximumMeters == blockBefore.maximumMeters &&
        blockAfter.upperElevationMeters - blockAfter.lowerElevationMeters == blockBefore.upperElevationMeters - blockBefore.lowerElevationMeters &&
        anchorAfter.upperElevationMeters == anchorBefore.upperElevationMeters && sampleElevation(anchorCenter) == anchorAfter.upperElevationMeters &&
        sampleElevation(blockCenter) == blockAfter.upperElevationMeters && stepWest() == blockAfter.upperElevationMeters &&
        render::world::buildSurfaceDropFaces(relief, faces) == 10 && faces[5].elevationsAndMaterial.x == blockAfter.upperElevationMeters;
    const bool impactLedger = trial.fall.impactHeatJoules == initialPotential &&
        trial.fall.groundImpulseNewtonSeconds == surfaceDropVoxelMassKilograms &&
        std::abs(trial.initialBondEnergyJoules + trial.actuatorWorkJoules - trial.fractureWorkJoules) < 1e-12 &&
        !advanceSurfaceDropTrial(trial, impactSeconds, testGravity);
    auto oneJump = SurfaceDropTrial{trial.siteFractureAgeSeconds};
    startSurfaceDropTrial(oneJump, testGravity);
    const bool jumpMatches = advanceSurfaceDropTrial(oneJump, 1.0, testGravity) && oneJump.fall.landed &&
        oneJump.fall.impactHeatJoules == trial.fall.impactHeatJoules &&
        oneJump.fall.groundImpulseNewtonSeconds == trial.fall.groundImpulseNewtonSeconds;
    startSurfaceDropTrial(trial, testGravity);
    placeSurfaceDropTrial(trial, relief);
    const bool replayRestores = relief.dropPlacement->blockBaseLayer == 1 && trial.fall.impactHeatJoules == 0.0;
    std::printf("[surface-drop] ledge=%d on-grid fall=%d landed geometry and collision=%d impact=%d jump=%d replay=%d\n",
        ledgeHeld, fallOnGrid, landedOnGround, impactLedger, jumpMatches, replayRestores);
    return ledgeHeld && fallOnGrid && landedOnGround && impactLedger && jumpMatches && replayRestores;
}

} // namespace derivean::application::test
