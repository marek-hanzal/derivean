#include "GpuContractTests.hpp"

#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"
#include "planet-surface-shear/constant/SurfaceShearFixture.hpp"
#include "planet-surface-shear/fn/AdvanceSurfaceShearTrial.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-shear-mesh/fn/BuildSurfaceShearFaces.hpp"
#include "surface-voxel-mesh/fn/BuildSurfaceVoxelFaces.hpp"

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
    const glm::dvec2 origin = relief.shearPlacement->originMeters;
    const auto sampleElevation = [&](glm::dvec2 footprint) {
        return sampleSurfaceReliefElevationMeters(relief, {footprint.x / radius, 1.0, footprint.y / radius}, radius);
    };
    const double startingElevation = sampleElevation(origin);
    trial.running = true;
    if (!advanceSurfaceShearTrial(trial, 10.0) || trial.running) return false;
    placeSurfaceShearTrial(trial, relief);
    const glm::dvec2 destination = origin + glm::dvec2{trial.travel.secondDisplacementMeters, 0.0};
    const auto [carrier, specimen] = buildSurfaceShearBoxes(*relief.shearPlacement, 0.0);
    const glm::dvec2 exposedLiquid{(specimen.maximumMeters.x + carrier.maximumMeters.x) / 2.0, destination.y};
    std::array<render::world::SurfaceVoxelFace, render::world::maximumSurfaceShearFaces> faces{};
    const auto faceCount = render::world::buildSurfaceShearFaces(relief, faces);
    const bool followsSolid = startingElevation == 0.125 && sampleElevation(origin) == 0.0 &&
        sampleElevation(destination) == startingElevation && sampleElevation(exposedLiquid) == 0.0 &&
        carrier.minimumMeters.x < specimen.minimumMeters.x && carrier.maximumMeters.x > specimen.maximumMeters.x &&
        faceCount == faces.size() && faces[5].elevationsAndMaterial.x == startingElevation &&
        faces[5].footprintMeters.x == static_cast<float>(specimen.minimumMeters.x);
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
    std::printf("[surface-relief] moving solid mesh and support=%d momentum and energy=%d\n", followsSolid, balanceCloses);
    return followsSolid && balanceCloses;
}

} // namespace

bool verifySurfaceRelief() {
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
    explorer.chartMeters = {-99.9, 0.0};
    advanceSurfaceExplorer(explorer, {.lateral = -1.0}, radius, 9.81, 100000.0, 0.1, &relief);
    const bool wallStopsWalking = explorer.chartMeters.x == -99.9 && explorer.altitudeMeters == 0.0;
    explorer.chartMeters = {-100.1, 0.0};
    advanceSurfaceExplorer(explorer, {.lateral = 1.0}, radius, 9.81, 100000.0, 0.1, &relief);
    const bool dropsWithGravity = localGround() == eastElevation && explorer.altitudeMeters > 1.9 &&
        explorer.altitudeMeters < 2.0 && explorer.radialVelocityMetersPerSecond < 0.0;
    advanceSurfaceExplorer(explorer, {}, radius, 9.81, 100000.0, 1.0, &relief);
    const bool landsOnRelief = explorer.altitudeMeters == 0.0 &&
        std::abs(radialEyeElevation() - eyeHeightMeters - eastElevation) < 1e-8;

    toggleSurfaceFlight(explorer);
    explorer.altitudeMeters = 10.0;
    const double flightElevation = radialEyeElevation();
    advanceSurfaceExplorer(explorer, {.lateral = -1.0}, radius, 9.81, 100000.0, 0.1, &relief);
    const bool levelFlight = localGround() == 0.0 && std::abs(radialEyeElevation() - flightElevation) < 1e-8;
    std::printf("[surface-relief] occupancy=%d faces=%d capacity=%d support=%d cull=%d wall=%d fall=%d landing=%d level flight=%d\n",
        voxelOccupancy, exposedFaces, fitsAllFaces, followsGround, rendersBelowReference, wallStopsWalking, dropsWithGravity,
        landsOnRelief, levelFlight);
    return voxelOccupancy && exposedFaces && fitsAllFaces && followsGround && rendersBelowReference && wallStopsWalking &&
        dropsWithGravity && landsOnRelief && levelFlight && verifySurfaceShearMotion(radius, relief);
}

} // namespace derivean::application::test
