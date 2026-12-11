#include "GpuContractTests.hpp"
#include "OffscreenGpuReadbackTarget.hpp"
#include "PlanetSurfaceMotionChecks.hpp"
#include "SurfaceCollisionStreamingTests.hpp"
#include "SurfaceFlightControlsTests.hpp"
#include "SurfaceVoxelGridProbe.hpp"
#include "VerifySurfaceWallTexels.hpp"
#include "eclipse/CenteredSolarShadow.hpp"

#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "thermal-globe/PreviewSpaceSkyFixture.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <optional>
#include <vector>

namespace derivean::application::test {

bool verifyPlanetSurface(render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine::surfaceExplorer;
    constexpr double radius = simulation::secularThermal::planetReferenceRadiusMeters;
    if (!verifySurfaceExplorerMotion() || !verifySurfaceFlightControls() || !verifySurfaceDestination() ||
        !verifyChunkTransitions() || !verifySurfaceCollisionStreaming()) {
        return false;
    }

    constexpr std::uint32_t width = 1280U;
    constexpr std::uint32_t height = 720U;
    auto* const device = graphicsDevice.deviceHandle();
    OffscreenGpuReadbackTarget readbackTarget;
    auto* const depth = graphicsDevice.prepareDepthTarget(width, height);
    render::world::PlanetSurfaceRenderer renderer;
    if (!depth || !readbackTarget.initialize(graphicsDevice, width, height) || !renderer.initialize(graphicsDevice)) {
        return false;
    }

    constexpr double initialSurfaceTemperatureKelvin = 4'000.0;
    constexpr double cooledSurfaceTemperatureKelvin = 2'300.0;
    SurfaceChunkStream stream{};
    SurfaceExplorer explorer;
    updateSurfaceChunkStream(stream, explorer.chartMeters);
    const auto previewSkyLayout = buildPreviewSpaceSkyLayout();
    auto skyLayout = previewSkyLayout;
    int nearSurfaceContrast = 0;
    int distantSurfaceContrast = 0;

    const auto sampleFrame = [&](double temperature, bool readback, double& elapsedMilliseconds,
                                 std::array<int, 2>& brightness, const SurfaceRelief* terrain = nullptr,
                                 std::optional<double> probeWallEastMeters = std::nullopt, bool showVoxelGrid = false,
                                 SurfaceVoxelGridProbe* gridProbe = nullptr,
                                 double wallLayerHeightMeters = surfaceVoxelHeightMeters) {
        const auto start = std::chrono::steady_clock::now();
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (!commands) {
            return false;
        }
        if (!renderer.draw(commands, readbackTarget.colorTexture(), depth, explorer, stream, radius,
                           static_cast<float>(temperature), static_cast<float>(width) / height, skyLayout, terrain,
                           nullptr, showVoxelGrid)) {
            SDL_CancelGPUCommandBuffer(commands);
            return false;
        }
        if (readback && !readbackTarget.recordDownload(commands)) {
            SDL_CancelGPUCommandBuffer(commands);
            return false;
        }
        const bool finished = readbackTarget.submitAndWait(commands);
        elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        if (!finished || !readback) {
            return finished;
        }
        const auto* pixels = readbackTarget.mapPixels();
        if (!pixels) {
            return false;
        }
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
        bool surfaceCovered = true;
        for (auto pixel = (height * 2U / 3U) * width; pixel < height * width; ++pixel) {
            const auto* color = pixels + pixel * 4U;
            surfaceCovered = surfaceCovered && color[0] + color[1] + color[2] > 45;
        }
        const bool voxelTexels = !probeWallEastMeters ||
                                 verifySurfaceWallTexels(luminance, readSurfaceExplorerView(explorer, radius, terrain),
                                                         *probeWallEastMeters, wallLayerHeightMeters, width, height);
        if (gridProbe) {
            readSurfaceVoxelGridProbe(*gridProbe, luminance, readSurfaceExplorerView(explorer, radius, terrain), width,
                                      height);
        }
        readbackTarget.unmapPixels();
        return surfaceCovered && voxelTexels;
    };

    std::array<int, 2> hot{}, cold{};
    double elapsedMilliseconds = 0.0;
    if (!sampleFrame(initialSurfaceTemperatureKelvin, true, elapsedMilliseconds, hot)) {
        return false;
    }
    const int hotContrast = nearSurfaceContrast;
    if (!sampleFrame(cooledSurfaceTemperatureKelvin, true, elapsedMilliseconds, cold)) {
        return false;
    }
    std::printf("[planet-surface] voxel grain contrast %d/%d levels (hot/cooled), %d at distance\n", hotContrast,
                nearSurfaceContrast, distantSurfaceContrast);
    if (hotContrast < 4 || nearSurfaceContrast < 4 || hotContrast > 35 || nearSurfaceContrast > 35 ||
        distantSurfaceContrast > 2) {
        return false;
    }
    std::printf("[planet-surface] sky %d/%d and ground %d/%d at %.1f/%.1f K\n", hot[0], cold[0], hot[1], cold[1],
                initialSurfaceTemperatureKelvin, cooledSurfaceTemperatureKelvin);
    if (hot[0] != cold[0] || hot[1] <= cold[1] + 12 || cold[1] <= cold[0] + 4) {
        return false;
    }
    for (const double altitude : {0.0, 100'000.0}) {
        explorer.altitudeMeters = altitude;
        std::array<double, 9> timings{};
        for (auto& frameTime : timings) {
            if (!sampleFrame(cooledSurfaceTemperatureKelvin, false, frameTime, cold)) {
                return false;
            }
        }
        std::sort(timings.begin(), timings.end());
        std::printf(
            "[planet-surface] %.0f m altitude: %zu visible chunks, median %.2f ms (1280x720, frame submit and fence)\n",
            altitude, renderer.visibleChunkCount(), timings[timings.size() / 2]);
        if (renderer.visibleChunkCount() == 0U) {
            return false;
        }
    }

    const auto grid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::standardPlanetarySubdivisionLevel, radius);
    const auto& boundary = grid->edges.front();
    const auto vector = [](auto direction) {
        return glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
    };
    const auto edgeCenter =
        glm::normalize(vector(boundary.voronoiStartDirection) + vector(boundary.voronoiEndDirection));
    const auto towardHigher = glm::normalize(vector(grid->cellDirections[boundary.secondCellIndex]) -
                                             vector(grid->cellDirections[boundary.firstCellIndex]));
    explorer = placeSurfaceExplorer(edgeCenter - 6.0 * towardHigher / radius);
    explorer.yawRadians = std::atan2(glm::dot(towardHigher, explorer.east), -glm::dot(towardHigher, explorer.south));
    SurfaceRelief terrain{};
    terrain.planetaryCells = buildPlanetarySurfaceRelief(grid);
    terrain.planetaryCells->cellColumns[boundary.firstCellIndex] = makeSurfaceVoxelColumn(-32.0);
    refreshPlanetarySurfaceReliefBounds(*terrain.planetaryCells);
    for (double altitude : {24.0, 100'000.0}) {
        explorer.altitudeMeters = altitude;
        explorer.pitchRadians = altitude < 100.0 ? -0.5 : -0.3;
        const bool covered = sampleFrame(cooledSurfaceTemperatureKelvin, true, elapsedMilliseconds, cold, &terrain);
        std::array<double, 9> timings{};
        for (auto& frameTime : timings) {
            if (!sampleFrame(cooledSurfaceTemperatureKelvin, false, frameTime, cold, &terrain)) {
                return false;
            }
        }
        std::sort(timings.begin(), timings.end());
        std::printf("[planet-surface] across a 32 m L=4 step at %.0f m: %zu visible chunks, median %.2f ms, roof "
                    "and wall cover=%d\n",
                    altitude, renderer.visibleChunkCount(), timings[timings.size() / 2], covered);
        if (!covered) {
            return false;
        }
    }

    explorer = placeSurfaceExplorer(edgeCenter - 0.4 * towardHigher / radius);
    explorer.east = glm::normalize(towardHigher - glm::dot(towardHigher, explorer.up) * explorer.up);
    explorer.south = glm::cross(explorer.east, explorer.up);
    explorer.chartMeters.y = 0.5 / surfaceCellsPerMeter;
    explorer.yawRadians = 0.5 * std::numbers::pi;
    const double wallEastMeters = -radius * glm::dot(towardHigher, explorer.up) / glm::dot(towardHigher, explorer.east);
    const double snappedWall = std::round(wallEastMeters * surfaceCellsPerMeter) / surfaceCellsPerMeter;
    if (!sampleFrame(cooledSurfaceTemperatureKelvin, true, elapsedMilliseconds, cold, &terrain, snappedWall)) {
        return false;
    }
    const auto verifyGrid = [&](const char* face, SurfaceVoxelGridProbe& probe, const SurfaceRelief* relief) {
        if (!sampleFrame(cooledSurfaceTemperatureKelvin, true, elapsedMilliseconds, cold, relief, std::nullopt, false,
                         &probe)) {
            return false;
        }
        const auto gridOff = probe.brightness;
        return sampleFrame(cooledSurfaceTemperatureKelvin, true, elapsedMilliseconds, cold, relief, std::nullopt, true,
                           &probe) &&
               verifySurfaceVoxelGridProbe(face, gridOff, probe.brightness);
    };
    constexpr double halfCellMeters = 0.5 / surfaceCellsPerMeter;
    const auto wallView = readSurfaceExplorerView(explorer, radius, &terrain);
    const double bottom = std::floor(wallView.eyeMeters.y / surfaceVoxelHeightMeters) * surfaceVoxelHeightMeters;
    const double middle = bottom + 0.5 * surfaceVoxelHeightMeters;
    SurfaceVoxelGridProbe wallProbe{{
        glm::dvec3{snappedWall, bottom, halfCellMeters},
        {snappedWall, middle, 0.0},
        {snappedWall, middle, 0.25 * halfCellMeters},
        {snappedWall, middle, halfCellMeters},
    }};
    if (!verifyGrid("wall", wallProbe, &terrain)) {
        return false;
    }

    const auto sampleWallAtSolarElevation = [&](double verticalDirection) {
        const auto sun = glm::normalize(-explorer.east + verticalDirection * explorer.up);
        skyLayout.sunDirectionAndIrradianceScale = glm::vec4(glm::vec3(sun), 1.0f);
        return sampleFrame(181.0, true, elapsedMilliseconds, cold, &terrain, std::nullopt, false, &wallProbe)
                   ? wallProbe.brightness[2]
                   : -1;
    };
    const int dayWall = sampleWallAtSolarElevation(1.0);
    const int nightWall = sampleWallAtSolarElevation(-1.0);
    const glm::vec3 wallPosition(
        surfaceDirectionToWorld(explorer, wallProbe.pointsMeters[2] / radius + glm::dvec3{0.0, 1.0, 0.0}));
    const glm::vec3 sunDirection(glm::normalize(-explorer.east + explorer.up));
    skyLayout.eclipseGeometry = centerSolarShadowOn(wallPosition, sunDirection);
    skyLayout.solarDiscAndEclipseModes.w = 1.0f;
    const int eclipsedWall = sampleWallAtSolarElevation(1.0);
    skyLayout = previewSkyLayout;
    const bool planetBlocksSun = nightWall >= 0 && dayWall > nightWall + 20;
    std::printf("[planet-surface-horizon] Wall in daylight %d, Sun below the horizon %d (%s).\n", dayWall, nightWall,
                planetBlocksSun ? "PASS" : "FAIL");
    if (!planetBlocksSun) {
        return false;
    }
    const bool eclipseBlocksSun = eclipsedWall >= 0 && std::abs(eclipsedWall - nightWall) <= 1;
    std::printf("[planet-surface-eclipse] Wall daylight %d, eclipse %d, night %d (%s).\n", dayWall, eclipsedWall,
                nightWall, eclipseBlocksSun ? "PASS" : "FAIL");
    if (!eclipseBlocksSun) {
        return false;
    }

    constexpr double sunriseAltitude = 0.001;
    const glm::vec3 sunriseDirection(glm::normalize(-explorer.east + std::tan(sunriseAltitude) * explorer.up));
    skyLayout.eclipseGeometry = centerSolarShadowOn(wallPosition, sunriseDirection);
    skyLayout.solarDiscAndEclipseModes.w = 0.0f;
    const int clearSunrise = sampleWallAtSolarElevation(std::tan(sunriseAltitude));
    skyLayout.solarDiscAndEclipseModes.w = 1.0f;
    const auto sampleHorizonOccultation = [&](double lunarAltitude) {
        const auto lunarDirection = glm::normalize(-explorer.east + std::tan(lunarAltitude) * explorer.up);
        const float moonRadius = skyLayout.eclipseGeometry.moonCenterAndRadius.w;
        const float moonDistance = moonRadius / std::sin(0.00452f);
        skyLayout.eclipseGeometry.moonCenterAndRadius = {wallPosition + glm::vec3(lunarDirection) * moonDistance,
                                                         moonRadius};
        return sampleWallAtSolarElevation(std::tan(sunriseAltitude));
    };
    const int hiddenOccultation = sampleHorizonOccultation(-0.00472);
    const int visibleOccultation = sampleHorizonOccultation(0.0030);
    const auto sampleHorizonDiscWall = [&](double solarAltitudeRadians) {
        const glm::vec3 direction(glm::normalize(-explorer.east + std::tan(solarAltitudeRadians) * explorer.up));
        skyLayout.eclipseGeometry = centerSolarShadowOn(wallPosition, direction);
        skyLayout.solarDiscAndEclipseModes.w = 0.0f;
        return sampleWallAtSolarElevation(std::tan(solarAltitudeRadians));
    };
    const int justAboveHorizonWall = sampleHorizonDiscWall(0.0001);
    const int justBelowHorizonWall = sampleHorizonDiscWall(-0.0001);
    const int strictlyBelowDiscHorizonWall = sampleHorizonDiscWall(-0.006);
    skyLayout = previewSkyLayout;
    const bool smoothHorizonDiscTransition = justAboveHorizonWall > nightWall + 10 &&
                                             justBelowHorizonWall > nightWall + 10 &&
                                             std::abs(justAboveHorizonWall - justBelowHorizonWall) <= 6 &&
                                             std::abs(strictlyBelowDiscHorizonWall - nightWall) <= 1;
    const bool clipsOccultation = hiddenOccultation >= 0 && std::abs(clearSunrise - hiddenOccultation) <= 1 &&
                                  visibleOccultation >= 0 && visibleOccultation < clearSunrise - 15 &&
                                  smoothHorizonDiscTransition;
    std::printf("[planet-surface-eclipse-horizon] Wall clear %d, hidden overlap %d, visible overlap %d, "
                "horizon +/-0.0001/-0.006 rad %d/%d/%d (%s).\n",
                clearSunrise, hiddenOccultation, visibleOccultation, justAboveHorizonWall, justBelowHorizonWall,
                strictlyBelowDiscHorizonWall, clipsOccultation ? "PASS" : "FAIL");
    if (!clipsOccultation) {
        return false;
    }

    explorer = {};
    explorer.chartMeters = {halfCellMeters, halfCellMeters};
    explorer.pitchRadians = -0.5 * std::numbers::pi;
    SurfaceVoxelGridProbe floorProbe{{
        glm::dvec3{0.0, 0.0, halfCellMeters},
        {halfCellMeters, 0.0, 0.0},
        {0.25 * halfCellMeters, 0.0, halfCellMeters},
        {halfCellMeters, 0.0, halfCellMeters},
    }};
    if (!verifyGrid("floor", floorProbe, nullptr)) {
        return false;
    }

    // Verify per-cell GPU blackbody emission across a flat Voronoi seam (300 K cold cell vs 1800 K magma cell)
    // under night lighting, while the fallback uniform temperature remains cold (300 K).
    std::vector<double> flatElevations(grid->totalCellCount, 0.0);
    std::vector<double> seamTemperatures(grid->totalCellCount, 300.0);
    seamTemperatures[boundary.secondCellIndex] = 1'800.0;
    SurfaceRelief seamEmissionTerrain{
        .planetaryCells = buildPlanetarySurfaceRelief(grid, flatElevations, seamTemperatures),
    };
    explorer = placeSurfaceExplorer(edgeCenter);
    explorer.east = glm::normalize(towardHigher - glm::dot(towardHigher, explorer.up) * explorer.up);
    explorer.south = glm::cross(explorer.east, explorer.up);
    explorer.altitudeMeters = 8.0;
    explorer.pitchRadians = -0.5 * std::numbers::pi;
    skyLayout.sunDirectionAndIrradianceScale = glm::vec4(glm::vec3(-explorer.up), 1.0f);
    SurfaceVoxelGridProbe seamEmissionProbe{{
        glm::dvec3{-2.0, 0.0, 0.0},
        glm::dvec3{2.0, 0.0, 0.0},
        glm::dvec3{-1.0, 0.0, 0.0},
        glm::dvec3{1.0, 0.0, 0.0},
    }};
    const bool renderedSeam = sampleFrame(300.0, true, elapsedMilliseconds, cold, &seamEmissionTerrain, std::nullopt,
                                          false, &seamEmissionProbe);
    skyLayout = previewSkyLayout;
    const bool perCellEmissionDistinct = renderedSeam &&
                                         seamEmissionProbe.brightness[1] > seamEmissionProbe.brightness[0] + 40 &&
                                         seamEmissionProbe.brightness[3] > seamEmissionProbe.brightness[2] + 40;
    std::printf("[planet-surface-cell-emission] 300 K cell %d/%d vs 1800 K neighbor %d/%d (%s)\n",
                seamEmissionProbe.brightness[0], seamEmissionProbe.brightness[2], seamEmissionProbe.brightness[1],
                seamEmissionProbe.brightness[3], perCellEmissionDistinct ? "PASS" : "FAIL");
    if (!perCellEmissionDistinct) {
        return false;
    }

    return verifySurfaceTeleport(graphicsDevice, renderer, readbackTarget.colorTexture(), depth, {width, height});
}

} // namespace derivean::application::test
