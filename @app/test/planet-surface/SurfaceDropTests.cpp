#include "GpuContractTests.hpp"

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-drop/constant/SurfaceDropFixture.hpp"
#include "planet-surface-drop/fn/PlaceSurfaceLedge.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-ledge/fn/EvaluatePostImpactLedge.hpp"
#include "surface-drop-mesh/fn/BuildSurfaceDropFaces.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

bool verifySurfaceDrop() {
    engine::surfaceExplorer::SurfacePlayerCollision collision;
    using namespace engine::surfaceExplorer;
    using namespace simulation::postImpact;
    constexpr double radius = surfaceRadiusMeters;
    constexpr double gravity = surfaceGravityMetersPerSecondSquared;
    constexpr double daySeconds = 86400.0;
    const auto warm = evaluateSurfaceCooling({{10.0 * daySeconds}, MantleConvection::Enabled});
    const auto held = evaluateSurfaceCooling({{daySeconds}, MantleConvection::Disabled});
    const auto jumped = evaluateSurfaceCooling({{10.0 * daySeconds}, MantleConvection::Disabled});
    const auto later = evaluateSurfaceCooling({{100.0 * daySeconds}, MantleConvection::Disabled});
    if (!warm || !held || !jumped || !later) return false;
    const auto& bond = jumped->patch.centerLidBond;
    if (warm->ledge.solid || !held->ledge.solid || held->ledge.fall || held->patch.centerLidBond.fractureAgeSeconds ||
        !bond.contact || !bond.contact->broken || !bond.fractureAgeSeconds || !jumped->ledge.fall || !later->ledge.fall) return false;
    const auto reference = makeSurfaceVoxelColumn(0.0, radius);
    SurfaceRelief relief{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, snapSurfaceFootprintWidthCells(200.0), reference, {}};
    relief.columns.fill(reference);
    placeSurfaceLedge(warm->ledge, relief);
    if (relief.dropPlacement) return false;
    placeSurfaceLedge(held->ledge, relief);
    if (!relief.dropPlacement) return false;
    const auto cell = relief.dropPlacement->fallingCell;
    const auto [anchorBefore, blockBefore] = buildSurfaceDropBoxes(*relief.dropPlacement, 0.0);
    const auto blockCenter = readSurfaceVoxelCellCenterMeters(cell);
    const auto anchorCenter = readSurfaceVoxelCellCenterMeters(cell - glm::ivec2{1, 0});
    const auto sampleElevation = [&](glm::dvec2 footprint) {
        return sampleSurfaceReliefElevationMeters(relief, {footprint.x / radius, 1.0, footprint.y / radius}, radius);
    };
    const auto stepWest = [&]() {
        collision.invalidateTerrain();
        SurfaceExplorer explorer;
        constexpr double initialDistanceMeters = 0.6;
        explorer.chartMeters = blockCenter + glm::dvec2{initialDistanceMeters, 0.0};
        explorer.yawRadians = 0.0;
        explorer.pitchRadians = 0.0;
        for (int step = 0; step < 20 && explorer.chartMeters.x > blockCenter.x; ++step) {
            advanceSurfaceExplorer(collision, explorer, {.lateral = -1.0}, radius, gravity, 100000.0, 1.0 / 90.0, &relief);
        }
        return readSurfaceExplorerGroundElevationMeters(explorer, radius, &relief);
    };
    std::array<render::world::SurfaceVoxelFace, render::world::maximumSurfaceDropFaces> faces{};
    const bool ledgeHeld = blockBefore.lowerElevationMeters == surfaceDropClearanceMeters &&
        blockBefore.upperElevationMeters == 2.0 * surfaceDropClearanceMeters &&
        sampleElevation(blockCenter) == blockBefore.upperElevationMeters && stepWest() == blockBefore.upperElevationMeters &&
        render::world::buildSurfaceDropFaces(relief, faces) == 11 && faces[10].elevationsAndMaterial.z == -2.0f;
    const double impactSeconds = std::sqrt(2.0 * surfaceDropClearanceMeters / gravity);
    const auto inFlight = evaluatePostImpactLedge(true, bond.fractureAgeSeconds, *bond.fractureAgeSeconds + impactSeconds / 2.0,
        surfaceDropVoxelMassKilograms, surfaceDropClearanceMeters, gravity);
    if (!inFlight || !inFlight->fall) return false;
    placeSurfaceLedge(*inFlight, relief);
    const auto& falling = *inFlight->fall;
    const double weight = surfaceDropVoxelMassKilograms * gravity;
    const double initialPotential = weight * surfaceDropClearanceMeters;
    const double midfallEnergy = weight * falling.clearanceMeters +
        0.5 * surfaceDropVoxelMassKilograms * falling.downwardSpeedMetersPerSecond * falling.downwardSpeedMetersPerSecond;
    // The absolute fracture age consumes some precision when adding a fraction of a second.
    const bool fallOnGrid = !falling.landed && falling.impactHeatJoules == 0.0 &&
        std::abs(falling.clearanceMeters - 0.75 * surfaceDropClearanceMeters) < 1e-9 &&
        std::abs(midfallEnergy - initialPotential) < 1e-12 && relief.dropPlacement->blockBaseLayer == 1;
    placeSurfaceLedge(jumped->ledge, relief);
    const auto& landed = *jumped->ledge.fall;
    const auto [anchorAfter, blockAfter] = buildSurfaceDropBoxes(*relief.dropPlacement, 0.0);
    const bool landedOnGround = landed.landed && landed.downwardSpeedMetersPerSecond == 0.0 &&
        blockAfter.lowerElevationMeters == 0.0 && blockAfter.upperElevationMeters == surfaceDropClearanceMeters &&
        blockAfter.minimumMeters == blockBefore.minimumMeters && blockAfter.maximumMeters == blockBefore.maximumMeters &&
        blockAfter.upperElevationMeters - blockAfter.lowerElevationMeters == blockBefore.upperElevationMeters - blockBefore.lowerElevationMeters &&
        anchorAfter.upperElevationMeters == anchorBefore.upperElevationMeters && sampleElevation(anchorCenter) == anchorAfter.upperElevationMeters &&
        sampleElevation(blockCenter) == blockAfter.upperElevationMeters && stepWest() == blockAfter.upperElevationMeters &&
        render::world::buildSurfaceDropFaces(relief, faces) == 10 && faces[5].elevationsAndMaterial.x == blockAfter.upperElevationMeters;
    const bool impactLedger = landed.impactHeatJoules == initialPotential &&
        std::abs(landed.groundImpulseNewtonSeconds - weight * impactSeconds) < 1e-12 &&
        bond.contact->initialElasticEnergyJoules == bond.contact->newSurfaceEnergyJoules &&
        bond.contact->remainingElasticEnergyJoules == 0.0 && bond.contact->releasedMechanicalEnergyJoules == 0.0;
    placeSurfaceLedge(later->ledge, relief);
    const bool jumpPersists = relief.dropPlacement->blockBaseLayer == 0 && later->ledge.fall->landed &&
        later->ledge.fall->impactHeatJoules == landed.impactHeatJoules && later->patch.centerLidBond.fractureAgeSeconds == bond.fractureAgeSeconds;
    placeSurfaceLedge(held->ledge, relief);
    const bool replayRestores = relief.dropPlacement->blockBaseLayer == 1 && sampleElevation(blockCenter) == blockBefore.upperElevationMeters;
    std::printf("[surface-drop] ledge=%d on-grid fall=%d landed geometry and collision=%d impact=%d persists=%d replay=%d\n",
        ledgeHeld, fallOnGrid, landedOnGround, impactLedger, jumpPersists, replayRestores);
    return ledgeHeld && fallOnGrid && landedOnGround && impactLedger && jumpPersists && replayRestores;
}

} // namespace derivean::application::test
