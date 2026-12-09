// 276 lines. This suite checks the local voxel fixture shared by surface rendering and movement.
#include "GpuContractTests.hpp"

#include "elastic-shear/fn/EvaluateSimpleShear.hpp"
#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"
#include "planet-surface-shear/constant/SurfaceShearFixture.hpp"
#include "planet-surface-shear/fn/AdvanceSurfaceShearTrial.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "rigid-bond/fn/ComputeRigidBondForce.hpp"
#include "shear-bond-fracture/fn/EvaluateShearBondLoading.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-shear-mesh/fn/BuildSurfaceShearFaces.hpp"
#include "surface-voxel-mesh/fn/BuildSurfaceVoxelFaces.hpp"
#include "ultramafic-fracture/constant/UltramaficShearFractureReference.hpp"
#include "viscous-momentum-exchange/fn/AdvanceViscousMomentum.hpp"
#include "viscous-momentum-exchange/fn/ComputeViscousCoupling.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

namespace {

bool verifySurfaceShearMotion(double radius, engine::surfaceExplorer::SurfaceRelief relief) {
    using namespace engine::surfaceExplorer;
    relief.columns.fill(relief.reference);
    auto trial = makeSurfaceShearTrial(10.0 * 86400.0);
    placeSurfaceShearTrial(trial, relief);
    if (!relief.shearPlacement) return false;
    const glm::dvec2 origin = readSurfaceVoxelCellCenterMeters(relief.shearPlacement->initialDrivenCell);
    const glm::dvec2 north{0.0, -shearSpecimenWidthMeters};
    const auto sampleElevation = [&](glm::dvec2 footprint) {
        return sampleSurfaceReliefElevationMeters(relief, {footprint.x / radius, 1.0, footprint.y / radius}, radius);
    };
    const double startingElevation = sampleElevation(origin);
    trial.running = true;
    if (!advanceSurfaceShearTrial(trial, 0.5)) return false;
    placeSurfaceShearTrial(trial, relief);
    const bool accumulatesOnGrid = trial.travel.secondDisplacementMeters > 0.0 &&
        trial.travel.secondDisplacementMeters < shearSpecimenWidthMeters &&
        relief.shearPlacement->carrierOffsetCells == 0 && relief.shearPlacement->drivenOffsetCells == 0 &&
        relief.shearPlacement->followerOffsetCells == 0 &&
        sampleElevation(origin) == startingElevation && sampleElevation(origin + north) == startingElevation;
    bool maintainsContact = true;
    for (int step = 0; trial.running && step < 1000; ++step) {
        if (!advanceSurfaceShearTrial(trial, 0.01)) return false;
        placeSurfaceShearTrial(trial, relief);
        const auto placement = *relief.shearPlacement;
        maintainsContact = maintainsContact && std::abs(placement.carrierOffsetCells - placement.drivenOffsetCells) <= 1 &&
            placement.drivenOffsetCells == placement.followerOffsetCells;
    }
    if (trial.running) return false;
    const auto placement = *relief.shearPlacement;
    const glm::dvec2 destination = origin + glm::dvec2{placement.drivenOffsetCells * shearSpecimenWidthMeters, 0.0};
    const auto [carrier, specimen, follower] = buildSurfaceShearBoxes(*relief.shearPlacement, 0.0);
    const glm::dvec2 exposedLiquid{(specimen.maximumMeters.x + carrier.maximumMeters.x) / 2.0, destination.y};
    std::array<render::world::SurfaceVoxelFace, render::world::maximumSurfaceShearFaces> faces{};
    const auto faceCount = render::world::buildSurfaceShearFaces(relief, faces);
    const bool followsSolid = startingElevation == 0.125 && sampleElevation(origin) == 0.0 && sampleElevation(origin + north) == 0.0 &&
        sampleElevation(destination) == startingElevation && sampleElevation(destination + north) == startingElevation &&
        sampleElevation(exposedLiquid) == 0.0 && placement.drivenOffsetCells == 3 && placement.carrierOffsetCells == 4 &&
        carrier.minimumMeters.x <= specimen.minimumMeters.x && carrier.maximumMeters.x >= specimen.maximumMeters.x &&
        carrier.minimumMeters.y == specimen.maximumMeters.y - shearSpecimenWidthMeters &&
        carrier.maximumMeters.y == specimen.maximumMeters.y &&
        faceCount == 10 && faces[5].elevationsAndMaterial.x == startingElevation &&
        faces[5].footprintMeters.x == static_cast<float>(specimen.minimumMeters.x) &&
        faces[5].footprintMeters.y == static_cast<float>(follower.minimumMeters.y);
    const auto& momentum = trial.travel.momentum;
    const double liquidMomentum = momentum.firstMomentumKilogramMetersPerSecond;
    const double solidMomentum = momentum.secondMomentumKilogramMetersPerSecond;
    const double initialMomentum = surfaceShearInitialMomentum.firstMomentumKilogramMetersPerSecond;
    const double liquidMass = surfaceShearFace.firstMassKilograms;
    const double solidMass = surfaceShearFace.secondMassKilograms;
    const double initialEnergy = initialMomentum * initialMomentum / (2.0 * liquidMass);
    const double remainingEnergy = liquidMomentum * liquidMomentum / (2.0 * liquidMass) +
        solidMomentum * solidMomentum / (2.0 * solidMass);
    constexpr double roundoffTolerance = 1e-12;
    const bool balanceCloses = solidMomentum > 0.0 && momentum.accumulatedHeatJoules > 0.0 &&
        std::abs(liquidMomentum + solidMomentum - initialMomentum) < roundoffTolerance &&
        std::abs(initialEnergy - remainingEnergy - momentum.accumulatedHeatJoules) < roundoffTolerance;
    std::printf("[surface-relief] whole-cell travel=%d contact=%d mesh and support=%d momentum and energy=%d\n",
        accumulatesOnGrid, maintainsContact, followsSolid, balanceCloses);
    return accumulatesOnGrid && maintainsContact && followsSolid && balanceCloses;
}

bool verifySurfaceShearFracture(double radius, engine::surfaceExplorer::SurfaceRelief relief) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::ultramaficFracture;
    constexpr double fractureAge = 10.0 * 86400.0;
    constexpr double bondArea = shearSpecimenWidthMeters * shearSpecimenHeightMeters;
    const double initialForce = simulation::viscousMomentumExchange::computeViscousCouplingKilogramsPerSecond(surfaceShearFace) *
        surfaceShearInitialMomentum.firstMomentumKilogramMetersPerSecond / surfaceShearFace.firstMassKilograms;
    const double peakBondForce = simulation::rigidBond::computeRigidBondForceNewtons(initialForce,
        surfaceShearVoxelMassKilograms, surfaceShearVoxelMassKilograms);
    const auto peakElasticLoad = simulation::elasticShear::evaluateSimpleShear(
        {shearSpecimenWidthMeters, bondArea, untreatedShearModulusPascals, peakBondForce});
    if (!peakElasticLoad) return false;
    const auto flowLoading = simulation::shearBondFracture::evaluateShearBondLoading(peakElasticLoad->lateralDisplacementMeters,
        shearSpecimenWidthMeters, bondArea, untreatedShearModulusPascals, untreatedShearFractureEnergyJoulesPerSquareMeter);
    const bool flowIsSubcritical = flowLoading && flowLoading->elasticEnergyJoules > 0.0 && flowLoading->fractureWorkJoules == 0.0;
    const auto loadingTime = simulation::viscousMomentumExchange::computeViscousMomentumRelaxationSeconds(surfaceShearFace);
    if (!loadingTime) return false;
    auto control = makeSurfaceShearTrial(fractureAge);
    auto loading = control;
    startSurfaceShearTrial(control, SurfaceShearRun::Flow);
    startSurfaceShearTrial(loading, SurfaceShearRun::LoadToFailure);
    if (!advanceSurfaceShearTrial(control, *loadingTime) || !advanceSurfaceShearTrial(loading, *loadingTime * 0.5) ||
        loading.bond.fractureWorkJoules != 0.0 || !advanceSurfaceShearTrial(loading, *loadingTime * 0.5)) return false;
    const auto before = control.travel.momentum;
    const auto after = loading.travel.momentum;
    constexpr double tolerance = 1e-12;
    const auto near = [](double actual, double expected) { return std::abs(actual - expected) < tolerance; };
    const bool preservesMomentumAtFracture = before.secondMomentumKilogramMetersPerSecond > 0.0 &&
        near(after.firstMomentumKilogramMetersPerSecond, before.firstMomentumKilogramMetersPerSecond) &&
        near(after.secondMomentumKilogramMetersPerSecond + loading.freeFollowerMomentumKilogramMetersPerSecond,
            before.secondMomentumKilogramMetersPerSecond) &&
        near(after.secondMomentumKilogramMetersPerSecond, loading.freeFollowerMomentumKilogramMetersPerSecond) &&
        near(loading.followerDisplacementMeters, control.travel.secondDisplacementMeters);
    const double releasedMomentum = loading.freeFollowerMomentumKilogramMetersPerSecond;
    auto oneJump = makeSurfaceShearTrial(fractureAge);
    startSurfaceShearTrial(oneJump, SurfaceShearRun::LoadToFailure);
    if (!advanceSurfaceShearTrial(loading, 10.0) || !advanceSurfaceShearTrial(oneJump, 10.0)) return false;
    const auto final = loading.travel.momentum;
    const auto shearFace = readSurfaceShearFace(loading);
    const auto kineticEnergy = [](double momentum, double mass) { return momentum * momentum / (2.0 * mass); };
    const double initialEnergy = kineticEnergy(surfaceShearInitialMomentum.firstMomentumKilogramMetersPerSecond, shearFace.firstMassKilograms);
    const double finalEnergy = kineticEnergy(final.firstMomentumKilogramMetersPerSecond, shearFace.firstMassKilograms) +
        kineticEnergy(final.secondMomentumKilogramMetersPerSecond, shearFace.secondMassKilograms) +
        kineticEnergy(releasedMomentum, surfaceShearVoxelMassKilograms);
    const auto work = loading.bond;
    const bool balanceCloses = near(releasedMomentum, loading.freeFollowerMomentumKilogramMetersPerSecond) &&
        near(final.firstMomentumKilogramMetersPerSecond + final.secondMomentumKilogramMetersPerSecond + releasedMomentum,
            surfaceShearInitialMomentum.firstMomentumKilogramMetersPerSecond) &&
        near(initialEnergy + work.appliedWorkJoules,
            finalEnergy + final.accumulatedHeatJoules + work.fractureWorkJoules + work.elasticEnergyJoules) &&
        work.fractureWorkJoules > 9.23 && work.fractureWorkJoules < 9.24 && work.elasticEnergyJoules == 0.0 &&
        near(oneJump.travel.secondDisplacementMeters, loading.travel.secondDisplacementMeters) &&
        near(oneJump.followerDisplacementMeters, loading.followerDisplacementMeters);
    relief.columns.fill(relief.reference);
    placeSurfaceShearTrial(loading, relief);
    const auto placement = *relief.shearPlacement;
    const auto [carrier, driven, follower] = buildSurfaceShearBoxes(placement, 0.0);
    const glm::dvec2 followerCenter = readSurfaceVoxelCellCenterMeters(
        placement.initialDrivenCell + glm::ivec2{placement.followerOffsetCells, -1});
    const auto sampleElevation = [&](glm::dvec2 footprint) {
        return sampleSurfaceReliefElevationMeters(relief, {footprint.x / radius, 1.0, footprint.y / radius}, radius);
    };
    std::array<render::world::SurfaceVoxelFace, render::world::maximumSurfaceShearFaces> faces{};
    const bool geometrySplits = placement.drivenOffsetCells == 3 && placement.followerOffsetCells == 2 &&
        carrier.minimumMeters.x <= driven.minimumMeters.x && carrier.maximumMeters.x >= driven.maximumMeters.x &&
        sampleElevation(followerCenter) == follower.upperElevationMeters &&
        sampleElevation(followerCenter + glm::dvec2{shearSpecimenWidthMeters, 0.0}) == 0.0 &&
        render::world::buildSurfaceShearFaces(relief, faces) == faces.size() &&
        faces[10].footprintMeters.x == static_cast<float>(follower.minimumMeters.x);
    std::printf("[surface-relief] flow below threshold=%d fracture continuity=%d ledger and replay=%d separated cells=%d\n",
        flowIsSubcritical, preservesMomentumAtFracture, balanceCloses, geometrySplits);
    return flowIsSubcritical && preservesMomentumAtFracture && balanceCloses && geometrySplits;
}

bool verifySurfaceStairs(double radius) {
    engine::surfaceExplorer::SurfacePlayerCollision collision;
    using namespace engine::surfaceExplorer;
    const auto flat = makeSurfaceVoxelColumn(0.0, radius);
    SurfaceRelief relief{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, 8, flat, {}};
    relief.columns.fill(flat);
    constexpr double stairHeight = 2 * surfaceVoxelHeightMeters;
    relief.columns[3] = makeSurfaceVoxelColumn(stairHeight, radius);
    relief.columns[4] = makeSurfaceVoxelColumn(2.0 * stairHeight, radius);
    relief.columns[5] = makeSurfaceVoxelColumn(3.0 * stairHeight, radius);
    const auto walkEast = [&](int steps) {
        SurfaceExplorer walker;
        walker.chartMeters = {-2.0, 0.0};
        walker.yawRadians = 0.0;
        collision.invalidateTerrain();
        for (int step = 0; step < steps; ++step) {
            advanceSurfaceExplorer(collision, walker, {.lateral = 1.0}, radius, 9.81, 100000.0, 1.0 / 120.0, &relief);
        }
        return readSurfaceExplorerGroundElevationMeters(walker, radius, &relief);
    };
    const bool climbsStairs = walkEast(75) == 3.0 * stairHeight;
    relief.columns[5] = makeSurfaceVoxelColumn(1.0, radius);
    const bool stopsAtTallRiser = walkEast(120) == 2.0 * stairHeight;
    std::printf("[surface-relief] successive stair risers=%d tall riser behind stairs=%d\n", climbsStairs, stopsAtTallRiser);
    return climbsStairs && stopsAtTallRiser;
}

} // namespace

bool verifySurfaceRelief() {
    engine::surfaceExplorer::SurfacePlayerCollision collision;
    using namespace engine::surfaceExplorer;
    constexpr double radius = simulation::postImpact::surfaceRadiusMeters;
    const auto flat = makeSurfaceVoxelColumn(0.0, radius);
    const auto solidified = makeSurfaceVoxelColumn(-2.01, radius);
    using simulation::postImpact::postImpactPatchCenterIndex;
    SurfaceRelief relief{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0},
        snapSurfaceFootprintWidthCells(200.03), flat, {}};
    relief.columns.fill(flat);
    relief.columns[postImpactPatchCenterIndex] = solidified;
    const double eastElevation = surfaceVoxelColumnElevationMeters(solidified);
    const bool voxelOccupancy = relief.columnWidthCells == 1600 && eastElevation == -2.0 &&
        solidified.volumeChangeCubicMetersPerSquareMeter == -2.01 &&
        surfaceVoxelColumnElevationMeters(makeSurfaceVoxelColumn(-0.02, radius)) == 0.0 &&
        readSurfaceVoxelColumn(relief, {-100.01, 0.0}).topLayer == flat.topLayer &&
        readSurfaceVoxelColumn(relief, {-100.0, -100.0}).topLayer == solidified.topLayer &&
        readSurfaceVoxelColumn(relief, {99.99, 99.99}).topLayer == solidified.topLayer &&
        readSurfaceVoxelColumn(relief, {100.0, 0.0}).topLayer == flat.topLayer &&
        readSurfaceVoxelColumn(relief, {0.0, 100.0}).topLayer == flat.topLayer;

    std::array<render::world::SurfaceVoxelFace, render::world::maximumSurfaceVoxelFaces> faceStorage{};
    const auto faces = render::world::buildSurfaceVoxelFaces(relief, faceStorage);
    const bool exposedFaces = faces.size() == 5 &&
        faces[0].footprintMeters == glm::vec4(-100.0f, -100.0f, 100.0f, 100.0f) &&
        faces[0].elevationsAndMaterial == glm::vec4(-2.0f, -2.0f, 0.0f, 5.0f) &&
        faces[1].footprintMeters == glm::vec4(-100.0f, -100.0f, -100.0f, 100.0f) &&
        faces[1].elevationsAndMaterial == glm::vec4(-2.0f, 0.0f, 1.0f, 4.0f);
    auto alternating = relief;
    for (std::size_t column = 0; column < alternating.columns.size(); ++column) {
        alternating.columns[column] = makeSurfaceVoxelColumn(column % 2 == 0 ? -1.0 : -2.0, radius);
    }
    const bool fitsAllFaces = render::world::buildSurfaceVoxelFaces(alternating, faceStorage).size() == faceStorage.size();

    SurfaceExplorer explorer;
    explorer.chartMeters = {0.0, 0.0};
    const auto localGround = [&] { return readSurfaceExplorerGroundElevationMeters(explorer, radius, &relief); };
    const auto radialEyeElevation = [&] {
        const auto view = readSurfaceExplorerView(explorer, radius, &relief);
        return glm::length(view.eyeMeters + glm::dvec3(0, radius, 0)) - radius;
    };
    const bool followsGround = localGround() == eastElevation &&
        std::abs(radialEyeElevation() - eastElevation - eyeHeightMeters) < 1e-8;

    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, explorer.chartMeters);
    std::vector<glm::vec4> visible;
    render::world::selectVisibleSurfaceChunks(stream, readSurfaceExplorerView(explorer, radius, &relief), radius,
        0.6, 16.0 / 9.0, visible, &relief);
    const bool rendersBelowReference = !visible.empty();

    explorer.yawRadians = explorer.pitchRadians = 0.0;
    explorer.chartMeters = {-99.5, 0.0};
    advanceSurfaceExplorer(collision, explorer, {.lateral = -1.0}, radius, 9.81, 100000.0, 0.1, &relief);
    const double playerClearance = surfacePlayerRadiusMeters + surfacePlayerSkinMeters;
    const bool wallStopsWalking = std::abs(explorer.chartMeters.x + 100.0 - playerClearance) < 0.025 &&
        explorer.altitudeMeters == 0.0 && localGround() == eastElevation;
    advanceSurfaceExplorer(collision, explorer, {.forward = 1.0, .lateral = -1.0}, radius, 9.81, 100000.0, 0.1, &relief);
    const bool slidesAlongWall = explorer.chartMeters.y < -0.2 && localGround() == eastElevation && explorer.altitudeMeters == 0.0;
    explorer.chartMeters = {-100.1, 0.0};
    advanceSurfaceExplorer(collision, explorer, {.lateral = 1.0}, radius, 9.81, 100000.0, 0.15, &relief);
    const bool dropsWithGravity = localGround() == eastElevation && explorer.altitudeMeters > 1.8 &&
        explorer.altitudeMeters <= 2.0 && explorer.radialVelocityMetersPerSecond < 0.0;
    advanceSurfaceExplorer(collision, explorer, {}, radius, 9.81, 100000.0, 1.0, &relief);
    const bool landsOnRelief = explorer.altitudeMeters == 0.0 &&
        std::abs(radialEyeElevation() - eyeHeightMeters - eastElevation) < 1e-8;

    toggleSurfaceFlight(explorer);
    explorer.altitudeMeters = 10.0;
    const double flightElevation = radialEyeElevation();
    advanceSurfaceExplorer(collision, explorer, {.lateral = -1.0}, radius, 9.81, 100000.0, 0.1, &relief);
    const bool levelFlight = localGround() == 0.0 && std::abs(radialEyeElevation() - flightElevation) < 1e-4;
    std::printf("[surface-relief] occupancy=%d faces=%d capacity=%d support=%d cull=%d wall=%d slide=%d fall=%d landing=%d level flight=%d\n",
        voxelOccupancy, exposedFaces, fitsAllFaces, followsGround, rendersBelowReference, wallStopsWalking, slidesAlongWall,
        dropsWithGravity, landsOnRelief, levelFlight);
    return voxelOccupancy && exposedFaces && fitsAllFaces && followsGround && rendersBelowReference && wallStopsWalking && slidesAlongWall &&
        dropsWithGravity && landsOnRelief && levelFlight && verifySurfaceShearMotion(radius, relief) &&
        verifySurfaceShearFracture(radius, relief) && verifySurfaceStairs(radius);
}

} // namespace derivean::application::test
