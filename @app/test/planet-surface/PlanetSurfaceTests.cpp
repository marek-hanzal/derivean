// Offscreen surface and streaming acceptance suite, 421 lines. Shared readback keeps motion and mesh checks on one renderer.
#include "GpuContractTests.hpp"
#include "SurfaceFlightControlsTests.hpp"
#include "SurfaceCollisionStreamingTests.hpp"
#include "SurfaceVoxelGridProbe.hpp"
#include "VerifySurfaceWallTexels.hpp"
#include "eclipse/CenteredSolarShadow.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/fn/BuildPreviewSpaceSkyLayout.hpp"
#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-voxel-box/constant/SurfaceFixtureLayerHeight.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <optional>

namespace derivean::application::test {
namespace {

using namespace engine::surfaceExplorer;
constexpr double radius = simulation::postImpact::surfaceRadiusMeters;

[[nodiscard]] bool verifyMotion() {
    engine::surfaceExplorer::SurfacePlayerCollision collision;
    SurfaceExplorer explorer;
    explorer.pitchRadians = 0.7;
    const auto advance = [&](SurfaceMotion motion, double seconds) {
        advanceSurfaceExplorer(collision, explorer, motion, radius, 9.81, 100000.0, seconds);
    };
    advance({.forward = 1.0}, 1.0);
    constexpr double motionToleranceMeters = 1e-3;
    const bool walking = explorer.altitudeMeters == 0.0 &&
        std::abs(glm::length(explorer.chartMeters) - walkMetersPerSecond) < motionToleranceMeters;
    constexpr double jumpSeconds = 0.25;
    advance({.jump = true}, jumpSeconds);
    const double jumpHeight = jumpMetersPerSecond * jumpSeconds - 0.5 * 9.81 * jumpSeconds * jumpSeconds;
    const bool jumped = std::abs(explorer.altitudeMeters - jumpHeight) < motionToleranceMeters;
    advance({}, 1.0);
    const bool landed = explorer.altitudeMeters == 0.0;
    toggleSurfaceFlight(explorer);
    advance({.forward = 1.0, .accelerated = true}, 1.0);
    const double linearClimb = boostedFlightMetersPerSecond * std::sin(0.7);
    const double integratedClimb = flightBoostHeightMeters * std::expm1(linearClimb / flightBoostHeightMeters);
    const bool flightClimbed = explorer.altitudeMeters >= linearClimb &&
        explorer.altitudeMeters <= integratedClimb + motionToleranceMeters;
    const double heldAltitude = explorer.altitudeMeters;
    const auto heldPosition = explorer.chartMeters;
    advance({.accelerated = true}, 1.0);
    const bool boostAloneDidNotMove = explorer.altitudeMeters == heldAltitude &&
        glm::distance(heldPosition, explorer.chartMeters) < 1e-8;
    explorer.pitchRadians = 0.0;
    advance({.forward = 1.0, .accelerated = true}, 1.0);
    const bool levelBoostDidNotClimb = std::abs(explorer.altitudeMeters - heldAltitude) < motionToleranceMeters &&
        glm::distance(heldPosition, explorer.chartMeters) > boostedFlightMetersPerSecond;
    explorer.pitchRadians = 0.7;
    advance({.forward = -1.0, .accelerated = true}, 10.0);
    const bool flightStoppedAtGround = explorer.altitudeMeters == 0.0;
    advance({.forward = 1.0}, 1.0);
    const double flightExitAltitude = explorer.altitudeMeters;
    toggleSurfaceFlight(explorer);
    const bool exitedAboveGround = !explorer.flying && flightExitAltitude > 0.0 && explorer.altitudeMeters == flightExitAltitude;
    advance({}, 3.0);
    const bool landedAfterFlight = explorer.altitudeMeters == 0.0 && explorer.radialVelocityMetersPerSecond == 0.0;
    explorer.chartMeters = {reanchorDistanceMeters + 0.02, reanchorDistanceMeters * 0.1};
    const auto worldEye = [&] {
        const auto view = readSurfaceExplorerView(explorer, radius);
        return surfaceDirectionToWorld(explorer, view.eyeMeters + glm::dvec3(0, radius, 0));
    };
    const auto previousEye = worldEye();
    const auto previousGridCells = glm::ivec2(glm::floor(explorer.chartMeters * static_cast<double>(surfaceCellsPerMeter)));
    advance({}, 0.0);
    const auto currentGridCells = explorer.surfaceGridOriginCells +
        glm::uvec2(glm::ivec2(glm::floor(explorer.chartMeters * static_cast<double>(surfaceCellsPerMeter))));
    const bool reanchored = currentGridCells == glm::uvec2(previousGridCells) &&
        glm::length(explorer.chartMeters) < 1.0 / surfaceCellsPerMeter && glm::length(worldEye() - previousEye) < 1e-8 &&
        std::abs(glm::length(worldEye()) - (radius + eyeHeightMeters)) < 1e-8;
    std::printf("[planet-surface] walk=%d jump=%d land=%d flight=%d idle boost=%d level boost=%d clamp=%d flight-exit=%d reanchor=%d\n",
        walking, jumped, landed, flightClimbed, boostAloneDidNotMove, levelBoostDidNotClimb,
        flightStoppedAtGround, exitedAboveGround && landedAfterFlight, reanchored);
    return walking && jumped && landed && flightClimbed && boostAloneDidNotMove && levelBoostDidNotClimb &&
        flightStoppedAtGround && exitedAboveGround && landedAfterFlight && reanchored;
}

[[nodiscard]] bool verifySurfaceDestination() {
    engine::camera::CameraState camera;
    constexpr float aspectRatio = 16.0f / 9.0f;
    const auto center = pickSurfaceDestination(camera, {0.5f, 0.5f}, aspectRatio);
    const auto sky = pickSurfaceDestination(camera, {0.0f, 0.0f}, aspectRatio);
    const auto observer = glm::normalize(glm::dvec3(engine::camera::computeActiveCameraPosition(camera)));
    if (!center || sky || glm::length(*center - observer) > 1e-6) return false;

    camera.orbitalFlatMapEnabled = true;
    const auto flatCenter = pickSurfaceDestination(camera, {0.5f, 0.5f}, aspectRatio);
    const auto flatMargin = pickSurfaceDestination(camera, {0.0f, 0.0f}, aspectRatio);
    if (!flatCenter || flatMargin || glm::length(*flatCenter - glm::dvec3(1, 0, 0)) > 1e-10) return false;

    const auto landed = placeSurfaceExplorer(*center);
    const auto pole = placeSurfaceExplorer({0.0, 1.0, 0.0});
    const bool aboveDestination = !landed.flying && landed.altitudeMeters == 0.0 &&
        glm::length(surfaceExplorerDirection(landed, radius) - *center) < 1e-10;
    const bool poleBasis = std::abs(glm::length(pole.east) - 1.0) < 1e-10 && glm::dot(pole.east, pole.up) == 0.0;
    auto moved = landed;
    moved.chartMeters = {-1.25, 2.5};
    moved.surfaceGridOriginCells = {9U, 15U};
    moved.altitudeMeters = 3.0;
    moved.flying = true;
    const auto target = surfaceExplorerDirection(moved, radius);
    const auto nearby = relocateSurfaceExplorer(moved, target, radius);
    const bool preservesLocalLattice = nearby.surfaceGridOriginCells == moved.surfaceGridOriginCells &&
        nearby.up == moved.up && nearby.east == moved.east && nearby.south == moved.south &&
        glm::distance(nearby.chartMeters, moved.chartMeters) < 1e-8 && nearby.altitudeMeters == 0.0 && !nearby.flying;
    const auto far = relocateSurfaceExplorer(moved, -target, radius);
    const bool distantChart = far.chartMeters == glm::dvec2{} && glm::distance(far.up, -target) < 1e-14;
    std::printf("[planet-surface] globe and flat picks landed=%d pole=%d nearby lattice=%d distant chart=%d\n",
        aboveDestination, poleBasis, preservesLocalLattice, distantChart);
    return aboveDestination && poleBasis && preservesLocalLattice && distantChart;
}

[[nodiscard]] bool verifyChunkTransitions() {
    SurfaceChunkStream stream{};
    for (const glm::dvec2 center : {glm::dvec2{0, 0}, glm::dvec2{28, -80}, glm::dvec2{3636, -1465}}) {
        const auto started = std::chrono::steady_clock::now();
        updateSurfaceChunkStream(stream, center);
        const double streamMilliseconds = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - started).count();
        std::uint64_t totalArea = 0U;
        std::size_t stitched = 0U;
        for (const auto& chunk : stream.chunks) {
            totalArea += std::uint64_t(chunk.edgeMeters) * chunk.edgeMeters;
            std::uint8_t expectedEdges = 0U;
            std::uint8_t expectedFineEdges = 0U;
            const int east = chunk.westMeters + chunk.edgeMeters;
            const int south = chunk.northMeters + chunk.edgeMeters;
            for (const auto& other : stream.chunks) {
                if (&chunk == &other) continue;
                const int otherEast = other.westMeters + other.edgeMeters;
                const int otherSouth = other.northMeters + other.edgeMeters;
                const bool rowsOverlap = south > other.northMeters && otherSouth > chunk.northMeters;
                const bool columnsOverlap = east > other.westMeters && otherEast > chunk.westMeters;
                if (rowsOverlap && columnsOverlap) return false;
                const auto edge = (rowsOverlap && otherEast == chunk.westMeters ? westCoarseEdge : 0U) |
                    (rowsOverlap && other.westMeters == east ? eastCoarseEdge : 0U) |
                    (columnsOverlap && otherSouth == chunk.northMeters ? northCoarseEdge : 0U) |
                    (columnsOverlap && other.northMeters == south ? southCoarseEdge : 0U);
                if (edge == 0U) continue;
                if (std::max(chunk.edgeMeters, other.edgeMeters) > 2 * std::min(chunk.edgeMeters, other.edgeMeters)) {
                    return false;
                }
                if (other.edgeMeters > chunk.edgeMeters) expectedEdges |= static_cast<std::uint8_t>(edge);
                if (other.edgeMeters < chunk.edgeMeters) expectedFineEdges |= static_cast<std::uint8_t>(edge);
            }
            if (chunk.coarseEdges != expectedEdges || chunk.fineEdges != expectedFineEdges) return false;
            if (expectedEdges != 0U) ++stitched;
        }
        constexpr std::uint64_t chartWidth = 2 * outerSurfaceChartExtentMeters;
        if (totalArea != chartWidth * chartWidth || stitched == 0U || stream.chunks.size() > 7500U) return false;
        std::printf("[planet-surface] stream at %.0f/%.0f m: %zu chunks (%zu stitched) in %.2f ms\n",
            center.x, center.y, stream.chunks.size(), stitched, streamMilliseconds);
    }
    return true;
}

} // namespace

bool verifyPlanetSurface(render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyMotion() || !verifySurfaceFlightControls() || !verifySurfaceDestination() ||
        !verifyChunkTransitions() || !verifySurfaceCollisionStreaming()) return false;
    constexpr std::uint32_t width = 1280U;
    constexpr std::uint32_t height = 720U;
    auto* const device = graphicsDevice.deviceHandle();
    const SDL_GPUTextureCreateInfo textureInformation{
        .type = SDL_GPU_TEXTURETYPE_2D, .format = graphicsDevice.swapchainFormat(), .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
        .width = width, .height = height, .layer_count_or_depth = 1U, .num_levels = 1U, .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    const auto releaseTexture = [device](SDL_GPUTexture* texture) { if (texture != nullptr) SDL_ReleaseGPUTexture(device, texture); };
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> color(SDL_CreateGPUTexture(device, &textureInformation), releaseTexture);
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, width * height * 4U, 0U};
    const auto releaseTransfer = [device](SDL_GPUTransferBuffer* transfer) { if (transfer != nullptr) SDL_ReleaseGPUTransferBuffer(device, transfer); };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransfer)> download(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseTransfer);
    auto* const depth = graphicsDevice.prepareDepthTarget(width, height);
    render::world::PlanetSurfaceRenderer renderer;
    if (!depth || !color || !download || !renderer.initialize(graphicsDevice)) return false;

    const auto initial = simulation::postImpact::evaluatePostImpactCooling(0.0);
    const auto cooled = simulation::postImpact::evaluatePostImpactCooling(86'400.0);
    if (!initial || !cooled) return false;
    SurfaceChunkStream stream{};
    SurfaceExplorer explorer;
    updateSurfaceChunkStream(stream, explorer.chartMeters);
    const auto previewSkyLayout = render::world::buildPreviewSpaceSkyLayout();
    auto skyLayout = previewSkyLayout;
    int nearSurfaceContrast = 0;
    int distantSurfaceContrast = 0;
    const auto sampleFrame = [&](double temperature, bool readback, double& elapsedMilliseconds, std::array<int, 2>& brightness,
                                 const render::world::SurfaceHeatingPatch* terrain = nullptr,
                                 std::optional<double> probeWallEastMeters = std::nullopt, bool showVoxelGrid = false,
                                 SurfaceVoxelGridProbe* gridProbe = nullptr, double wallLayerHeightMeters = surfaceVoxelHeightMeters) {
        const auto start = std::chrono::steady_clock::now();
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (!commands) return false;
        if (!renderer.draw(commands, color.get(), depth, explorer, stream, radius, static_cast<float>(temperature),
                static_cast<float>(width) / height, skyLayout, terrain, nullptr, showVoxelGrid)) {
            SDL_CancelGPUCommandBuffer(commands);
            return false;
        }
        if (readback) {
            auto* copyPass = SDL_BeginGPUCopyPass(commands);
            if (!copyPass) {
                SDL_CancelGPUCommandBuffer(commands);
                return false;
            }
            const SDL_GPUTextureRegion source{.texture = color.get(), .w = width, .h = height, .d = 1U};
            const SDL_GPUTextureTransferInfo destination{.transfer_buffer = download.get(), .pixels_per_row = width, .rows_per_layer = height};
            SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
            SDL_EndGPUCopyPass(copyPass);
        }
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
        if (!fence) return false;
        const bool finished = SDL_WaitForGPUFences(device, true, &fence, 1U);
        SDL_ReleaseGPUFence(device, fence);
        elapsedMilliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        if (!finished || !readback) return finished;
        const auto* pixels = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, download.get(), false));
        if (!pixels) return false;
        const auto luminance = [&](std::uint32_t row, std::uint32_t column = width / 2U) {
            const auto* pixel = pixels + (row * width + column) * 4U;
            return (pixel[0] + pixel[1] + pixel[2]) / 3;
        };
        brightness = {luminance(height / 4U), luminance(3U * height / 4U)};
        const auto measureContrast = [&](std::uint32_t row) {
            int darkest = 255;
            int brightest = 0;
            for (auto column = width / 4U; column < 3U * width / 4U; ++column) {
                const int grain = luminance(row, column);
                darkest = std::min(darkest, grain);
                brightest = std::max(brightest, grain);
            }
            return brightest - darkest;
        };
        nearSurfaceContrast = measureContrast(11U * height / 12U);
        distantSurfaceContrast = measureContrast(height * 53U / 100U);
        // Below the horizon the sphere covers every pixel. A sky pixel here exposes a seam.
        bool surfaceCovered = true;
        for (auto pixel = (height * 2U / 3U) * width; pixel < height * width; ++pixel) {
            const auto* color = pixels + pixel * 4U;
            surfaceCovered = surfaceCovered && color[0] + color[1] + color[2] > 45;
        }
        const bool voxelTexels = !probeWallEastMeters || verifySurfaceWallTexels(luminance,
            readSurfaceExplorerView(explorer, radius, &terrain->relief), *probeWallEastMeters, wallLayerHeightMeters, width, height);
        if (gridProbe) {
            readSurfaceVoxelGridProbe(*gridProbe, luminance,
                readSurfaceExplorerView(explorer, radius, terrain ? &terrain->relief : nullptr), width, height);
        }
        SDL_UnmapGPUTransferBuffer(device, download.get());
        return surfaceCovered && voxelTexels;
    };
    std::array<int, 2> hot{}, cold{};
    double elapsedMilliseconds = 0.0;
    if (!sampleFrame(initial->surfaceTemperatureKelvin, true, elapsedMilliseconds, hot)) return false;
    const int hotContrast = nearSurfaceContrast;
    if (!sampleFrame(cooled->surfaceTemperatureKelvin, true, elapsedMilliseconds, cold)) return false;
    std::printf("[planet-surface] voxel grain contrast %d/%d levels (hot/cooled), %d at distance\n",
        hotContrast, nearSurfaceContrast, distantSurfaceContrast);
    if (hotContrast < 4 || nearSurfaceContrast < 4 || hotContrast > 35 || nearSurfaceContrast > 35 ||
        distantSurfaceContrast > 2) return false;
    std::printf("[planet-surface] sky %d/%d and ground %d/%d at %.1f/%.1f K\n", hot[0], cold[0], hot[1], cold[1],
        initial->surfaceTemperatureKelvin, cooled->surfaceTemperatureKelvin);
    if (hot[0] != cold[0] || hot[1] <= cold[1] + 12 || cold[1] <= cold[0] + 4) return false;
    for (const double altitude : {0.0, 100'000.0}) {
        explorer.altitudeMeters = altitude;
        std::array<double, 9> timings{};
        for (auto& frameTime : timings) {
            if (!sampleFrame(cooled->surfaceTemperatureKelvin, false, frameTime, cold)) return false;
        }
        std::sort(timings.begin(), timings.end());
        std::printf("[planet-surface] %.0f m altitude: %zu visible chunks, median %.2f ms (1280x720, frame submit and fence)\n",
            altitude, renderer.visibleChunkCount(), timings[timings.size() / 2]);
        if (renderer.visibleChunkCount() == 0U) return false;
    }
    const auto& grid = simulation::postImpact::postImpactPlanetGrid();
    const auto& boundary = grid.edges.front();
    const auto vector = [](auto direction) {
        return glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
    };
    const auto edgeCenter = glm::normalize(vector(boundary.voronoiStartDirection) + vector(boundary.voronoiEndDirection));
    const auto towardHigher = glm::normalize(vector(grid.cellDirections[boundary.secondCellIndex]) -
        vector(grid.cellDirections[boundary.firstCellIndex]));
    explorer = placeSurfaceExplorer(edgeCenter - 6.0 * towardHigher / radius);
    explorer.yawRadians = std::atan2(glm::dot(towardHigher, explorer.east), -glm::dot(towardHigher, explorer.south));
    render::world::SurfaceHeatingPatch terrain{{explorer.east, explorer.up, explorer.south, 0, {}, {}}, {}};
    terrain.relief.regions.emplace();
    terrain.relief.regions->columns[boundary.firstCellIndex] = makeSurfaceVoxelColumn(-32.0, radius);
    for (double altitude : {24.0, 100'000.0}) {
        explorer.altitudeMeters = altitude;
        explorer.pitchRadians = altitude < 100.0 ? -0.5 : -0.3;
        const bool covered = sampleFrame(cooled->surfaceTemperatureKelvin, true, elapsedMilliseconds, cold, &terrain);
        std::array<double, 9> timings{};
        for (auto& frameTime : timings) {
            if (!sampleFrame(cooled->surfaceTemperatureKelvin, false, frameTime, cold, &terrain)) return false;
        }
        std::sort(timings.begin(), timings.end());
        std::printf("[planet-surface] across a 32 m regional step at %.0f m: %zu visible chunks, median %.2f ms, roof and wall cover=%d\n",
            altitude, renderer.visibleChunkCount(), timings[timings.size() / 2], covered);
        if (!covered) return false;
    }
    // Face a wall at a fixed distance and axis so one physical voxel spans measurable texels.
    explorer = placeSurfaceExplorer(edgeCenter - 0.4 * towardHigher / radius);
    explorer.east = glm::normalize(towardHigher - glm::dot(towardHigher, explorer.up) * explorer.up);
    explorer.south = glm::cross(explorer.east, explorer.up);
    explorer.chartMeters.y = 0.5 / surfaceCellsPerMeter;
    explorer.yawRadians = 0.5 * std::numbers::pi;
    const double wallEastMeters = -radius * glm::dot(towardHigher, explorer.up) / glm::dot(towardHigher, explorer.east);
    const double snappedWall = std::round(wallEastMeters * surfaceCellsPerMeter) / surfaceCellsPerMeter;
    if (!sampleFrame(cooled->surfaceTemperatureKelvin, true, elapsedMilliseconds, cold, &terrain, snappedWall)) return false;
    const auto verifyGrid = [&](const char* face, SurfaceVoxelGridProbe& probe, const render::world::SurfaceHeatingPatch* relief) {
        if (!sampleFrame(cooled->surfaceTemperatureKelvin, true, elapsedMilliseconds, cold, relief, std::nullopt, false, &probe)) return false;
        const auto gridOff = probe.brightness;
        return sampleFrame(cooled->surfaceTemperatureKelvin, true, elapsedMilliseconds, cold, relief, std::nullopt, true, &probe) &&
            verifySurfaceVoxelGridProbe(face, gridOff, probe.brightness);
    };
    constexpr double halfCellMeters = 0.5 / surfaceCellsPerMeter;
    const auto wallView = readSurfaceExplorerView(explorer, radius, &terrain.relief);
    const double bottom = std::floor(wallView.eyeMeters.y / surfaceVoxelHeightMeters) * surfaceVoxelHeightMeters;
    const double middle = bottom + 0.5 * surfaceVoxelHeightMeters;
    SurfaceVoxelGridProbe wallProbe{{
        glm::dvec3{snappedWall, bottom, halfCellMeters},
        {snappedWall, middle, 0.0},
        {snappedWall, middle, 0.25 * halfCellMeters},
        {snappedWall, middle, halfCellMeters},
    }};
    if (!verifyGrid("wall", wallProbe, &terrain)) return false;

    // Identical incidence on the west-facing wall, with the Sun above and below the radial horizon.
    const auto sampleWallAtSolarElevation = [&](double verticalDirection) {
        const auto sun = glm::normalize(-explorer.east + verticalDirection * explorer.up);
        skyLayout.sunDirectionAndIrradianceScale = glm::vec4(glm::vec3(sun), 1.0f);
        return sampleFrame(181.0, true, elapsedMilliseconds, cold, &terrain, std::nullopt, false, &wallProbe) ?
            wallProbe.brightness[2] : -1;
    };
    const int dayWall = sampleWallAtSolarElevation(1.0);
    const int nightWall = sampleWallAtSolarElevation(-1.0);
    const glm::vec3 wallPosition(surfaceDirectionToWorld(explorer,
        wallProbe.pointsMeters[2] / radius + glm::dvec3{0.0, 1.0, 0.0}));
    const glm::vec3 sunDirection(glm::normalize(-explorer.east + explorer.up));
    skyLayout.eclipseGeometry = centerSolarShadowOn(wallPosition, sunDirection);
    skyLayout.solarDiscAndEclipseModes.w = 1.0f;
    const int eclipsedWall = sampleWallAtSolarElevation(1.0);
    skyLayout = previewSkyLayout;
    const bool planetBlocksSun = nightWall >= 0 && dayWall > nightWall + 20;
    std::printf("[planet-surface-horizon] Wall in daylight %d, Sun below the horizon %d (%s).\n",
        dayWall, nightWall, planetBlocksSun ? "PASS" : "FAIL");
    if (!planetBlocksSun) return false;
    const bool eclipseBlocksSun = eclipsedWall >= 0 && std::abs(eclipsedWall - nightWall) <= 1;
    std::printf("[planet-surface-eclipse] Wall daylight %d, eclipse %d, night %d (%s).\n",
        dayWall, eclipsedWall, nightWall, eclipseBlocksSun ? "PASS" : "FAIL");
    if (!eclipseBlocksSun) return false;

    // At sunrise a partial overlap entirely below the local horizon cannot darken this wall.
    constexpr double sunriseAltitude = 0.001;
    const glm::vec3 sunriseDirection(glm::normalize(-explorer.east + std::tan(sunriseAltitude) * explorer.up));
    const int clearSunrise = sampleWallAtSolarElevation(std::tan(sunriseAltitude));
    skyLayout.eclipseGeometry = centerSolarShadowOn(wallPosition, sunriseDirection);
    skyLayout.solarDiscAndEclipseModes.w = 1.0f;
    const auto sampleHorizonOccultation = [&](double lunarAltitude) {
        const auto lunarDirection = glm::normalize(-explorer.east + std::tan(lunarAltitude) * explorer.up);
        const float moonRadius = skyLayout.eclipseGeometry.moonCenterAndRadius.w;
        const float moonDistance = moonRadius / std::sin(0.00452f);
        skyLayout.eclipseGeometry.moonCenterAndRadius = {wallPosition + glm::vec3(lunarDirection) * moonDistance, moonRadius};
        return sampleWallAtSolarElevation(std::tan(sunriseAltitude));
    };
    const int hiddenOccultation = sampleHorizonOccultation(-0.00472);
    const int visibleOccultation = sampleHorizonOccultation(0.0030);
    skyLayout = previewSkyLayout;
    const bool clipsOccultation = hiddenOccultation >= 0 && std::abs(clearSunrise - hiddenOccultation) <= 1 &&
        visibleOccultation >= 0 && visibleOccultation < clearSunrise - 15;
    std::printf("[planet-surface-eclipse-horizon] Wall clear %d, hidden overlap %d, visible overlap %d (%s).\n",
        clearSunrise, hiddenOccultation, visibleOccultation, clipsOccultation ? "PASS" : "FAIL");
    if (!clipsOccultation) return false;

    explorer = {};
    explorer.chartMeters.y = halfCellMeters;
    explorer.yawRadians = 0.5 * std::numbers::pi;
    constexpr float fixtureWallEastMeters = 0.375f;
    const std::array fixtureFaces{render::world::SurfaceVoxelFace{
        {fixtureWallEastMeters, -4.0f, fixtureWallEastMeters, 4.0f}, {0.0f, 2.0f, -1.0f, 0.0f}}};
    render::world::SurfaceHeatingPatch fixture{{explorer.east, explorer.up, explorer.south, 0, {}, {}}, {}};
    fixture.fixtureFaces = fixtureFaces;
    if (!sampleFrame(cooled->surfaceTemperatureKelvin, true, elapsedMilliseconds, cold, &fixture, fixtureWallEastMeters,
            false, nullptr, surfaceFixtureLayerHeightMeters)) return false;

    explorer = {};
    explorer.chartMeters = {halfCellMeters, halfCellMeters};
    explorer.pitchRadians = -0.5 * std::numbers::pi;
    SurfaceVoxelGridProbe floorProbe{{
        glm::dvec3{0.0, 0.0, halfCellMeters},
        {halfCellMeters, 0.0, 0.0},
        {0.25 * halfCellMeters, 0.0, halfCellMeters},
        {halfCellMeters, 0.0, halfCellMeters},
    }};
    return verifyGrid("floor", floorProbe, nullptr) &&
        verifySurfaceTeleport(graphicsDevice, renderer, color.get(), depth, {width, height});
}
} // namespace derivean::application::test
