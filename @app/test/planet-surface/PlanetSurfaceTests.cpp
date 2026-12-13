#include "GpuContractTests.hpp"
#include "OffscreenGpuReadbackTarget.hpp"
#include "PlanetSurfaceMotionChecks.hpp"
#include "SurfaceCollisionStreamingTests.hpp"
#include "SurfaceFlightControlsTests.hpp"
#include "SurfaceVoxelGridProbe.hpp"
#include "TerrainGapDepth.hpp"
#include "TerrainHeightRangeTests.hpp"
#include "VerifySurfaceWallIllumination.hpp"
#include "VerifySurfaceWallTexels.hpp"

#include "SurfaceTestGrid.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "thermal-globe/PreviewSpaceSkyFixture.hpp"
#include "world-grid/constant/Resolution.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <optional>
#include <vector>

namespace derivean::application::test {

bool verifyPlanetSurface(render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine::surfaceExplorer;
    constexpr double radius = simulation::planet::planetReferenceRadiusMeters;
    if (!verifyTerrainHeightRanges() || !verifySurfaceExplorerMotion() || !verifySurfaceFlightControls() ||
        !verifySurfaceDestination() || !verifyChunkTransitions() || !verifySurfaceCollisionStreaming()) {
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

    SurfaceChunkStream stream{};
    SurfaceExplorer explorer;
    updateSurfaceChunkStream(stream, explorer.chartMeters);
    auto skyLayout = buildPreviewSpaceSkyLayout();
    skyLayout.sunDirectionAndIrradianceScale = glm::vec4(glm::vec3(explorer.up), 1.0f);
    int nearSurfaceContrast = 0;
    int distantSurfaceContrast = 0;

    const auto sampleFrame = [&](const SurfaceRelief* terrain = nullptr,
                                 std::optional<double> probeWallEastMeters = std::nullopt, bool showVoxelGrid = false,
                                 SurfaceVoxelGridProbe* gridProbe = nullptr,
                                 double wallLayerHeightMeters = surfaceVoxelHeightMeters) {
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (!commands) {
            return false;
        }
        if (!renderer.draw(commands, readbackTarget.colorTexture(), depth, explorer, stream, radius,
                           static_cast<float>(width) / height, skyLayout, terrain, nullptr, showVoxelGrid)) {
            SDL_CancelGPUCommandBuffer(commands);
            return false;
        }
        if (!readbackTarget.recordDownload(commands)) {
            SDL_CancelGPUCommandBuffer(commands);
            return false;
        }
        if (!readbackTarget.submitAndWait(commands)) {
            return false;
        }
        const auto* pixels = readbackTarget.mapPixels();
        if (!pixels) {
            return false;
        }
        const auto luminance = [&](std::uint32_t row, std::uint32_t column = width / 2U) {
            const auto* pixel = pixels + (row * width + column) * 4U;
            return (pixel[0] + pixel[1] + pixel[2]) / 3;
        };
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

    if (!sampleFrame()) {
        return false;
    }
    std::printf("[planet-surface] voxel grain contrast %d near, %d at distance\n", nearSurfaceContrast,
                distantSurfaceContrast);
    if (nearSurfaceContrast < 4 || nearSurfaceContrast > 35 || distantSurfaceContrast > 2 ||
        renderer.visibleChunkCount() == 0U) {
        return false;
    }

    const auto grid = buildSurfaceTestGrid(radius);
    const auto boundary = panelSeam(*grid);
    const auto vector = [](auto direction) {
        return glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
    };
    const auto edgeCenter = glm::normalize(vector(boundary.startDirection) + vector(boundary.endDirection));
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
        if (!sampleFrame(&terrain) || renderer.visibleChunkCount() == 0U) {
            return false;
        }
    }

    explorer = placeSurfaceExplorer(edgeCenter - 0.4 * towardHigher / radius);
    explorer.east = glm::normalize(towardHigher - glm::dot(towardHigher, explorer.up) * explorer.up);
    explorer.south = glm::cross(explorer.east, explorer.up);
    explorer.chartMeters.y = 0.5 / surfaceCellsPerMeter;
    explorer.yawRadians = 0.5 * std::numbers::pi;
    const double wallEastMeters = -radius * glm::dot(towardHigher, explorer.up) / glm::dot(towardHigher, explorer.east);
    skyLayout.sunDirectionAndIrradianceScale = glm::vec4(glm::vec3(glm::normalize(-explorer.east + explorer.up)), 1.0f);
    const double snappedWall = std::round(wallEastMeters * surfaceCellsPerMeter) / surfaceCellsPerMeter;
    if (!sampleFrame(&terrain, snappedWall)) {
        return false;
    }
    const auto verifyGrid = [&](const char* face, SurfaceVoxelGridProbe& probe, const SurfaceRelief* relief) {
        if (!sampleFrame(relief, std::nullopt, false, &probe)) {
            return false;
        }
        const auto gridOff = probe.brightness;
        return sampleFrame(relief, std::nullopt, true, &probe) &&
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

    if (!verifySurfaceWallIllumination(explorer, terrain, radius, skyLayout, wallProbe, sampleFrame)) {
        return false;
    }

    explorer = {};
    skyLayout.sunDirectionAndIrradianceScale = glm::vec4(glm::vec3(explorer.up), 1.0f);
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

    // Verify per-cell GPU blackbody emission across a flat panel seam (300 K cold cell vs 1800 K magma cell)
    // under night lighting with temperatures supplied by the two neighboring columns.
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
    const bool renderedSeam = sampleFrame(&seamEmissionTerrain, std::nullopt, false, &seamEmissionProbe);
    const bool perCellEmissionDistinct = renderedSeam &&
                                         seamEmissionProbe.brightness[1] > seamEmissionProbe.brightness[0] + 40 &&
                                         seamEmissionProbe.brightness[3] > seamEmissionProbe.brightness[2] + 40;
    std::printf("[planet-surface-cell-emission] 300 K cell %d/%d vs 1800 K neighbor %d/%d (%s)\n",
                seamEmissionProbe.brightness[0], seamEmissionProbe.brightness[2], seamEmissionProbe.brightness[1],
                seamEmissionProbe.brightness[3], perCellEmissionDistinct ? "PASS" : "FAIL");
    if (!perCellEmissionDistinct) {
        return false;
    }

    return verifyTerrainGapDepth(graphicsDevice, renderer, readbackTarget.colorTexture(), depth, {width, height}) &&
           verifySurfaceTeleport(graphicsDevice, renderer, readbackTarget.colorTexture(), depth, {width, height});
}

} // namespace derivean::application::test
