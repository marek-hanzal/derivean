#include "TerrainGapDepth.hpp"

#include "SurfaceTestGrid.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "planet-surface-picking/schema/SurfaceDepthProjection.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "thermal-globe/PreviewSpaceSkyFixture.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world/service/OrbitalGlobePicker.hpp"

#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/matrix.hpp>
#include <vector>

namespace derivean::application::test {

namespace {

using namespace engine::surfaceExplorer;
constexpr double radiusMeters = simulation::planet::planetReferenceRadiusMeters;
constexpr double halfVoxelMeters = 0.5 * surfaceVoxelHeightMeters;
constexpr double passageEndSouthMeters = -500.;
constexpr double floorMeters = -9.;
constexpr double ceilingMeters = -5.125;

// At 500 m the float chart spacing is about 0.031 mm. Allow 1 mm for projection,
// rasterization and depth reconstruction while resolving a 125 mm step.
constexpr double toleranceMeters = 0.001;

enum ChartAxis { east, elevation, south };

[[nodiscard]] SurfaceRelief buildGapRelief() {
    const auto grid = buildSurfaceTestGrid(radiusMeters);
    const world::MaterialFrame frame{
        .originMeters = {0., radiusMeters, 0.},
        .axes = {{{0., 0., -1.}, {-1., 0., 0.}, {0., 1., 0.}}},
    };
    const world::TerrainRift rift{17U, frame, -passageEndSouthMeters, 1., 4., 8., 1., 12.};
    const std::vector<double> displacementsMeters(grid->totalCellCount, 0.);
    SurfaceRelief relief{.planetaryCells = buildPlanetarySurfaceRelief(grid)};
    auto& planetary = *relief.planetaryCells;
    planetary.terrain = world::buildTerrain(*grid, displacementsMeters, {rift});
    if (planetary.terrain) {
        planetary.minimumTopLayer = makeSurfaceVoxelColumn(planetary.terrain->minimumHeightMeters).topLayer;
        planetary.maximumTopLayer = makeSurfaceVoxelColumn(planetary.terrain->maximumHeightMeters).topLayer;
        planetary.isUniformElevation = false;
    }
    return relief;
}

// Invert the projected chart at the recovered fragment, including the radial displacement.
[[nodiscard]] glm::dvec3 chartPositionMeters(glm::dvec3 position) {
    position.y += radiusMeters;
    return {radiusMeters * position.x / position.y, glm::length(position) - radiusMeters,
            radiusMeters * position.z / position.y};
}

[[nodiscard]] bool checkOccupancy(const SurfaceRelief& relief, SurfaceExplorer explorer, glm::dvec3 point,
                                  bool expected) {
    explorer.chartMeters = {point.x, point.z};
    const auto column = sampleSurfaceVoxelColumn(relief, surfaceGroundDirection(explorer, radiusMeters));
    const bool occupied = point.y <= surfaceVoxelColumnElevationMeters(column) &&
                          (!hasSurfaceGap(column) || point.y <= column.floorLayer * surfaceVoxelHeightMeters ||
                           point.y > column.ceilingLayer * surfaceVoxelHeightMeters);
    if (occupied != expected) {
        std::fprintf(
            stderr,
            "[terrain-gap] CPU at (%.6f, %.6f, %.6f) m occupied=%d expected=%d, floor/ceiling/top layers %d/%d/%d\n",
            point.x, point.y, point.z, occupied, expected, column.floorLayer, column.ceilingLayer, column.topLayer);
    }
    return occupied == expected;
}

} // namespace

bool verifyTerrainGapDepth(render::device::GraphicsDevice& graphicsDevice,
                           render::world::PlanetSurfaceRenderer& renderer, SDL_GPUTexture* color, SDL_GPUTexture* depth,
                           glm::uvec2 sizePixels) {
    const auto relief = buildGapRelief();
    if (!relief.planetaryCells->terrain) {
        std::fprintf(stderr, "[terrain-gap] Could not build the 2 m mouth, 8 m base rift\n");
        return false;
    }

    // Enter from the open slot so the player carries the real support below the roof.
    SurfacePlayerCollision collision;
    auto explorer = placeSurfaceExplorer({0., 1., 0.});
    explorer.chartMeters = {halfVoxelMeters, -480. + halfVoxelMeters};
    explorer.flying = true;
    explorer.altitudeMeters = 1.1;
    explorer.yawRadians = explorer.pitchRadians = 0.;
    advanceSurfaceExplorer(collision, explorer, {.lateral = 1., .cruiseMetersPerSecond = 5.}, radiusMeters,
                           simulation::gravity::standardGravityMetersPerSecondSquared, 1000., 0.5, &relief);
    const auto eye = chartPositionMeters(readSurfaceExplorerView(explorer, radiusMeters, &relief).eyeMeters);
    const glm::dvec3 expectedEye{2.5625, -6.25, -479.9375};
    if (!(glm::distance(eye, expectedEye) <= toleranceMeters)) {
        std::fprintf(stderr,
                     "[terrain-gap] Eye (%.6f, %.6f, %.6f) m expected (%.6f, %.6f, %.6f) m within %.4f m after entry\n",
                     eye.x, eye.y, eye.z, expectedEye.x, expectedEye.y, expectedEye.z, toleranceMeters);
        return false;
    }

    // The center ray stays in one transverse voxel for the entire 20.0625 m.
    // Check every column it crosses, including those on both sides of tile seams.
    auto sample = explorer;
    for (sample.chartMeters.y = expectedEye.z; sample.chartMeters.y > passageEndSouthMeters;
         sample.chartMeters.y -= surfaceVoxelHeightMeters) {
        const auto column = sampleSurfaceVoxelColumn(relief, surfaceGroundDirection(sample, radiusMeters));
        if (column.floorLayer * surfaceVoxelHeightMeters != floorMeters ||
            column.ceilingLayer * surfaceVoxelHeightMeters != ceilingMeters || column.topLayer <= column.ceilingLayer) {
            std::fprintf(stderr,
                         "[terrain-gap] CPU at south %.4f m floor/ceiling/top %.4f/%.4f/%.4f m, expected %.4f/%.4f m "
                         "with occupied roof\n",
                         sample.chartMeters.y, column.floorLayer * surfaceVoxelHeightMeters,
                         column.ceilingLayer * surfaceVoxelHeightMeters, surfaceVoxelColumnElevationMeters(column),
                         floorMeters, ceilingMeters);
            return false;
        }
    }

    auto* const device = graphicsDevice.deviceHandle();
    render::world::OrbitalGlobePicker picker;
    if (!picker.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[terrain-gap] Depth picker initialization failed: %s\n", SDL_GetError());
        return false;
    }
    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, explorer.chartMeters);
    render::world::SurfaceDepthProjection projection;
    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    if (!commands) {
        std::fprintf(stderr, "[terrain-gap] Command acquisition failed: %s\n", SDL_GetError());
        return false;
    }
    const float aspectRatio = static_cast<float>(sizePixels.x) / sizePixels.y;
    if (!renderer.draw(commands, color, depth, explorer, stream, radiusMeters, aspectRatio,
                       buildPreviewSpaceSkyLayout(), &relief, &projection)) {
        std::fprintf(stderr, "[terrain-gap] Surface draw failed: %s\n", SDL_GetError());
        SDL_CancelGPUCommandBuffer(commands);
        return false;
    }
    if (!SDL_SubmitGPUCommandBuffer(commands)) {
        std::fprintf(stderr, "[terrain-gap] Surface submission failed: %s\n", SDL_GetError());
        return false;
    }

    const render::world::OrbitalGlobeDepthFrame frame{
        depth, sizePixels, glm::inverse(glm::dmat4(projection.cameraRelativeViewProjection))};
    const auto checkFace = [&](const char* name, glm::vec2 pointer, ChartAxis axis, double expectedMeters) {
        if (!picker.submit(frame, pointer) || !SDL_WaitForGPUIdle(device)) {
            std::fprintf(stderr, "[terrain-gap] %s depth readback failed: %s\n", name, SDL_GetError());
            return false;
        }
        const auto result = picker.poll();
        if (!result || !result->position) {
            std::fprintf(stderr, "[terrain-gap] %s at (%.3f, %.3f) has no depth, expected %.6f m\n", name, pointer.x,
                         pointer.y, expectedMeters);
            return false;
        }
        const auto hit = chartPositionMeters(projection.eyeMeters + *result->position);
        const double errorMeters = hit[axis] - expectedMeters;
        // Check the two CPU voxels at this pixel's footprint, across the prescribed plane.
        const double inward = std::copysign(halfVoxelMeters, expectedMeters - eye[axis]);
        auto empty = hit;
        auto solid = hit;
        empty[axis] = expectedMeters - inward;
        solid[axis] = expectedMeters + inward;
        const bool depthMatches = std::abs(errorMeters) <= toleranceMeters;
        const bool boundary =
            checkOccupancy(relief, explorer, empty, false) && checkOccupancy(relief, explorer, solid, true);
        std::printf("[terrain-gap] %s (%.3f, %.3f) GPU hit (%.6f, %.6f, %.6f) m, expected %.6f m, error %+.6f m "
                    "tolerance %.4f m %s, CPU air/rock %s\n",
                    name, pointer.x, pointer.y, hit.x, hit.y, hit.z, expectedMeters, errorMeters, toleranceMeters,
                    depthMatches ? "PASS" : "FAIL", boundary ? "PASS" : "FAIL");
        return boundary && depthMatches;
    };

    // The underside drops 8 m over 3 m from -1 m. At voxel centers 2.5625 and
    // 2.9375 m the nearest layers are -41 and -49. At eye level the first solid
    // columns start at +/-3 m. Require a positive depth hit at the end of the rift.
    // A three-to-one lateral/upward slope hits the middle of the low step, 0.125 m above the eye.
    const float lowStepPointer = 0.5f + 3.f * 0.15f / aspectRatio;
    return checkFace("ceiling", {0.5f, 0.25f}, elevation, ceilingMeters) &&
           checkFace("low ceiling", {lowStepPointer, 0.35f}, elevation, -6.125) &&
           checkFace("floor", {0.5f, 0.75f}, elevation, floorMeters) &&
           checkFace("east wall", {0.75f, 0.5f}, east, 3.) && checkFace("west wall", {0.25f, 0.5f}, east, -3.) &&
           checkFace("through passage", {0.5f, 0.5f}, south, passageEndSouthMeters);
}

} // namespace derivean::application::test
