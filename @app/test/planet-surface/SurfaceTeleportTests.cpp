#include "SurfaceFlightControlsTests.hpp"

#include "SurfaceTestGrid.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface-teleport/service/SurfaceTeleport.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "thermal-globe/PreviewSpaceSkyFixture.hpp"
#include "world-material/schema/MaterialInventory.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"

#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::application::test {

namespace {

using namespace engine::surfaceExplorer;
constexpr double radiusMeters = simulation::planet::planetReferenceRadiusMeters;

bool verifyTeleportAcrossTicks(SurfaceTeleport& teleport, SDL_GPUDevice* device, const auto& rememberFrame) {
    world::MaterialInventory inventory{};
    inventory.grid = buildSurfaceTestGrid(radiusMeters);
    if (!inventory.grid) {
        return false;
    }
    const auto publish = [&](const std::shared_ptr<const SurfaceRelief>& previous,
                             std::vector<world::TerrainRift> rifts) {
        inventory.terrain = world::buildTerrain(*inventory.grid, {}, std::move(rifts));
        return inventory.terrain ? prepareSurfaceRelief(inventory, previous) : nullptr;
    };
    const auto first = publish(nullptr, {});
    const auto second = publish(first, {});
    if (!first || !second || second->revision <= first->revision) {
        return false;
    }

    auto camera = placeSurfaceExplorer({0., 1., 0.});
    // The player starts beyond the end of the rift. Only the crosshair points into the changed area.
    constexpr double halfLengthMeters = 5.;
    camera.chartMeters = {2.5625, halfLengthMeters + 0.5625};
    settleSurfaceLanding(camera, radiusMeters, *first);
    camera.flying = true;
    camera.altitudeMeters = 8.;
    camera.yawRadians = 0.;
    camera.pitchRadians = -1.35;
    const auto check = [&](const char* name, const std::shared_ptr<const SurfaceRelief>& presented,
                           const std::shared_ptr<const SurfaceRelief>& current, bool expected,
                           std::uint64_t currentRun = 7U, bool drawNextFrame = true) {
        if (!rememberFrame(camera, presented)) {
            return false;
        }
        teleport.request();
        // A subsequent frame looking into the sky must not replace the submitted terrain or ray.
        auto nextFrame = camera;
        nextFrame.pitchRadians = 1.;
        if (!teleport.pending() || (drawNextFrame && !rememberFrame(nextFrame, current)) ||
            !SDL_WaitForGPUIdle(device)) {
            return false;
        }
        auto destination = camera;
        const bool picked = teleport.applyCompleted(destination, radiusMeters, currentRun, *current);
        const bool moved = std::abs(destination.chartMeters.y) < halfLengthMeters && destination.altitudeMeters == 0. &&
                           destination.flying && destination.pitchRadians == camera.pitchRadians &&
                           destination.yawRadians == camera.yawRadians;
        const bool unchanged =
            destination.chartMeters == camera.chartMeters && destination.altitudeMeters == camera.altitudeMeters;
        std::printf("[surface-teleport] %s: revision %llu -> %llu, run 7 -> %llu, picked=%d, expected=%d\n", name,
                    static_cast<unsigned long long>(presented->revision),
                    static_cast<unsigned long long>(current->revision), static_cast<unsigned long long>(currentRun),
                    picked, expected);
        return !teleport.pending() && picked == expected && (expected ? moved : unchanged);
    };
    if (!check("terrain rebuilt before click", first, second, true, 7U, false) ||
        !check("terrain rebuilt during readback", first, second, true) ||
        !check("replaced world", first, first, false, 8U) || !check("older terrain", second, first, false)) {
        return false;
    }

    // Both openings displace the same volume into the same flanks. At 2.5625 m across the
    // fracture, the top stays fixed while the floor and ceiling move under it.
    const world::MaterialFrame frame{
        .originMeters = {0., radiusMeters, 0.},
        .axes = {{{0., 0., -1.}, {-1., 0., 0.}, {0., 1., 0.}}},
    };
    const auto opened = publish(second, {{17U, frame, halfLengthMeters, 1., 4., 8., 1., 12.}});
    const auto deepened = publish(opened, {{17U, frame, halfLengthMeters, 1., 3., 10., 1., 12.}});
    if (!opened || !deepened) {
        return false;
    }
    auto target = camera;
    target.chartMeters.y -= 2.;
    const auto direction = surfaceGroundDirection(target, radiusMeters);
    const auto before = sampleSurfaceVoxelColumn(*opened, direction);
    const auto after = sampleSurfaceVoxelColumn(*deepened, direction);
    const auto start = surfaceGroundDirection(camera, radiusMeters);
    if (sampleSurfaceVoxelColumn(*opened, start) != sampleSurfaceVoxelColumn(*second, start) ||
        sampleSurfaceVoxelColumn(*deepened, start) != sampleSurfaceVoxelColumn(*second, start) ||
        !hasSurfaceGap(before) || !hasSurfaceGap(after) || before.topLayer != after.topLayer ||
        before.floorLayer == after.floorLayer || before.ceilingLayer == after.ceilingLayer) {
        std::fprintf(stderr, "[surface-teleport] Invalid roof control, top/floor/ceiling layers %d/%d/%d -> %d/%d/%d\n",
                     before.topLayer, before.floorLayer, before.ceilingLayer, after.topLayer, after.floorLayer,
                     after.ceilingLayer);
        return false;
    }
    if (!check("surface changed before click", second, opened, false, 7U, false) ||
        !check("surface changed during readback", second, opened, false) || !check("roof", opened, opened, true) ||
        !check("changed gap under same roof", opened, deepened, false)) {
        return false;
    }
    // The last flank column rounds to zero. Its western neighbor gains one layer and exposes a wall.
    camera.chartMeters.x = target.chartMeters.x = 12.9375;
    const auto rim = surfaceGroundDirection(target, radiusMeters);
    target.chartMeters.x -= surfaceVoxelHeightMeters;
    const auto flank = surfaceGroundDirection(target, radiusMeters);
    if (sampleSurfaceVoxelColumn(*opened, rim).topLayer != 0 ||
        sampleSurfaceVoxelColumn(*opened, flank).topLayer != 1 ||
        !check("new wall beside unchanged voxel", second, opened, false)) {
        return false;
    }
    camera.chartMeters.x = 32.;
    return check("distant fracture", second, deepened, true);
}

} // namespace

bool verifySurfaceTeleport(render::device::GraphicsDevice& graphicsDevice,
                           render::world::PlanetSurfaceRenderer& renderer, SDL_GPUTexture* color, SDL_GPUTexture* depth,
                           glm::uvec2 sizePixels) {
    auto* const device = graphicsDevice.deviceHandle();
    SurfaceTeleport teleport;
    if (!teleport.initialize(graphicsDevice)) {
        return false;
    }
    auto explorer = placeSurfaceExplorer(glm::normalize(glm::dvec3(2.0, 1.0, -1.0)));
    explorer.flying = true;
    explorer.altitudeMeters = 24.0;
    explorer.yawRadians = 0.83;
    explorer.pitchRadians = -0.55;
    SurfaceChunkStream stream{};
    const float aspectRatio = static_cast<float>(sizePixels.x) / sizePixels.y;
    const auto synthetic = std::make_shared<const SurfaceRelief>(SurfaceRelief{.revision = 11U});
    const auto rememberFrame = [&](const SurfaceExplorer& camera, const std::shared_ptr<const SurfaceRelief>& relief) {
        updateSurfaceChunkStream(stream, camera.chartMeters);
        render::world::SurfaceDepthProjection projection;
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (!commands) {
            return false;
        }
        if (!renderer.draw(commands, color, depth, camera, stream, radiusMeters, aspectRatio,
                           buildPreviewSpaceSkyLayout(), relief.get(), &projection)) {
            SDL_CancelGPUCommandBuffer(commands);
            return false;
        }
        if (!SDL_SubmitGPUCommandBuffer(commands)) {
            return false;
        }
        teleport.rememberPresentedDepth(depth, sizePixels, projection, camera, radiusMeters, 7U, relief);
        return true;
    };

    const auto view = readSurfaceExplorerView(explorer, radiusMeters);
    const auto eyeFromCenter = view.eyeMeters + glm::dvec3(0.0, radiusMeters, 0.0);
    const double tangentHalfFieldOfView = std::tan(31.0 * std::numbers::pi / 180.0);
    const auto centerPixelOffset = glm::dvec2(1U - sizePixels.x % 2U, 1U - sizePixels.y % 2U) / glm::dvec2(sizePixels);
    const auto ray =
        glm::normalize(view.look + view.right * (centerPixelOffset.x * aspectRatio * tangentHalfFieldOfView) -
                       glm::cross(view.right, view.look) * (centerPixelOffset.y * tangentHalfFieldOfView));
    const double alongRay = glm::dot(eyeFromCenter, ray);
    const double distance =
        -alongRay -
        std::sqrt(alongRay * alongRay - (glm::dot(eyeFromCenter, eyeFromCenter) - radiusMeters * radiusMeters));
    const auto expectedDirection = glm::normalize(surfaceDirectionToWorld(explorer, eyeFromCenter + distance * ray));

    if (!rememberFrame(explorer, synthetic)) {
        return false;
    }
    explorer.pitchRadians = -0.2;
    teleport.request();
    if (!SDL_WaitForGPUIdle(device)) {
        return false;
    }
    const bool reachedGround =
        teleport.applyCompleted(explorer, radiusMeters, 7U, *synthetic) && explorer.flying &&
        explorer.altitudeMeters == 0.0 && explorer.pitchRadians == -0.2 &&
        glm::distance(expectedDirection, surfaceExplorerDirection(explorer, radiusMeters)) * radiusMeters < 0.005;

    // A revision change without detailed geometry cannot validate the original hit.
    explorer.pitchRadians = -0.55;
    explorer.altitudeMeters = 24.0;
    const auto beforeStaleRevision = explorer.chartMeters;
    if (!rememberFrame(explorer, synthetic)) {
        return false;
    }
    teleport.request();
    if (!SDL_WaitForGPUIdle(device)) {
        return false;
    }
    const bool staleRevisionIgnored =
        !teleport.applyCompleted(explorer, radiusMeters, 7U, SurfaceRelief{.revision = 12U}) &&
        explorer.chartMeters == beforeStaleRevision && explorer.altitudeMeters == 24.0;

    explorer.pitchRadians = 0.5;
    explorer.altitudeMeters = 12.0;
    const auto beforeSky = explorer.chartMeters;
    if (!rememberFrame(explorer, synthetic)) {
        return false;
    }
    teleport.request();
    if (!SDL_WaitForGPUIdle(device)) {
        return false;
    }
    const bool skyIgnored = !teleport.applyCompleted(explorer, radiusMeters, 7U, *synthetic) &&
                            explorer.chartMeters == beforeSky && explorer.altitudeMeters == 12.0;

    explorer.pitchRadians = -0.7;
    if (!rememberFrame(explorer, synthetic)) {
        return false;
    }
    teleport.request();
    teleport.cancel();
    if (!SDL_WaitForGPUIdle(device)) {
        return false;
    }
    const bool cancelled = !teleport.applyCompleted(explorer, radiusMeters, 7U, *synthetic) &&
                           explorer.chartMeters == beforeSky && explorer.altitudeMeters == 12.0;
    std::printf("[surface-teleport] last presented center=%d stale snapshot ignored=%d sky ignored=%d cancelled=%d\n",
                reachedGround, staleRevisionIgnored, skyIgnored, cancelled);
    return reachedGround && staleRevisionIgnored && skyIgnored && cancelled &&
           verifyTeleportAcrossTicks(teleport, device, rememberFrame);
}

} // namespace derivean::application::test
