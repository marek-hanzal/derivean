#include "GpuContractTests.hpp"
#include "OffscreenGpuReadbackTarget.hpp"
#include "thermal-globe/DisplacedGlobeChecks.hpp"
#include "thermal-globe/GlobeProjectionChecks.hpp"
#include "thermal-globe/PreviewSpaceSkyFixture.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

bool verifyGlobeStorage(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr std::uint32_t width = 1440U;
    constexpr std::uint32_t height = 900U;
    constexpr float aspectRatio = static_cast<float>(width) / static_cast<float>(height);
    auto* const device = graphicsDevice.deviceHandle();
    auto* const pipeline = render::world::acquireThermalGlobePipeline(graphicsDevice);
    render::world::SpaceSkyTextures textures;
    render::world::ThermalGlobeStorageBuffers storageBuffers;
    OffscreenGpuReadbackTarget readbackTarget;
    if (pipeline == nullptr || !textures.initialize(graphicsDevice) || !storageBuffers.initialize(graphicsDevice) ||
        !readbackTarget.initialize(graphicsDevice, width, height)) {
        std::fprintf(stderr, "[globe-storage] Initialization failed: %s\n", SDL_GetError());
        return false;
    }

    const auto skyLayout = buildPreviewSpaceSkyLayout();
    const std::uint8_t* pixels = nullptr;
    double lastFrameMilliseconds = 0.0;

    const auto renderAndReadback = [&](const engine::camera::CameraState& camera,
                                       const render::world::PlanetSurfaceMap& map, bool showGrid,
                                       engine::camera::OrbitalDiagnosticOverlayMode mode =
                                           engine::camera::OrbitalDiagnosticOverlayMode::CellArea) -> bool {
        auto* drawCommands = SDL_AcquireGPUCommandBuffer(device);
        if (drawCommands == nullptr) {
            return false;
        }
        if (!render::world::drawThermalGlobe(drawCommands, readbackTarget.colorTexture(), pipeline, textures,
                                             storageBuffers, camera, aspectRatio, map.grid->planetRadiusMeters,
                                             skyLayout, std::nullopt, &map, mode, showGrid)) {
            SDL_CancelGPUCommandBuffer(drawCommands);
            storageBuffers.finishSubmission(false);
            return false;
        }
        bool wasSubmitted = false;
        const bool drawn = readbackTarget.submitAndWait(drawCommands, &lastFrameMilliseconds, &wasSubmitted);
        storageBuffers.finishSubmission(wasSubmitted);
        if (!drawn) {
            return false;
        }
        pixels = readbackTarget.downloadAndMapPixels();
        return pixels != nullptr;
    };
    const auto unmapPixels = [&] {
        readbackTarget.unmapPixels();
    };
    const auto readPixelChannels = [&](std::uint32_t column, std::uint32_t row) {
        return readbackTarget.readRgb(pixels, column, row);
    };

    const auto verifyEncodedProjectionPixels =
        [&](const world::WorldGrid& grid, const engine::camera::CameraState& camera,
            const render::world::PlanetSurfaceMap& encodedMap, std::uint32_t startRow, std::uint32_t endRow,
            std::uint32_t rowStep, std::uint32_t startColumn, std::uint32_t endColumn, std::uint32_t columnStep,
            bool skipCenterMeridian, std::size_t& checkedOut, std::size_t& mismatchesOut) -> bool {
        if (!renderAndReadback(camera, encodedMap, false)) {
            return false;
        }
        checkedOut = 0U;
        mismatchesOut = 0U;
        std::array<bool, 6U> observedPanels{};
        for (std::uint32_t row = startRow; row <= endRow; row += rowStep) {
            for (std::uint32_t column = startColumn; column <= endColumn; column += columnStep) {
                if (skipCenterMeridian && std::abs(static_cast<int>(column) - static_cast<int>(width / 2U)) <= 5) {
                    continue;
                }
                const glm::vec2 normalizedPointer{
                    (static_cast<float>(column) + 0.5f) / static_cast<float>(width),
                    (static_cast<float>(row) + 0.5f) / static_cast<float>(height),
                };
                const auto hit =
                    engine::surfaceExplorer::pickSurfaceDestination(camera, normalizedPointer, aspectRatio);
                if (!hit) {
                    continue;
                }
                const world::Vector3Double direction{hit->x, hit->y, hit->z};
                const std::uint32_t expectedCell = world::locateSurfaceCell(grid, direction);
                if (expectedCell >= grid.totalCellCount) {
                    unmapPixels();
                    return false;
                }
                if (!isDirectionInsideSurfaceCell(grid, direction, expectedCell)) {
                    continue;
                }
                observedPanels[expectedCell / (grid.panelWidth * grid.panelWidth)] = true;
                const auto channels = readPixelChannels(column, row);
                const std::uint32_t renderedCellIndex = static_cast<std::uint32_t>(channels[0]) |
                                                        (static_cast<std::uint32_t>(channels[1]) << 8U) |
                                                        (static_cast<std::uint32_t>(channels[2]) << 16U);
                ++checkedOut;
                if (renderedCellIndex != expectedCell) {
                    ++mismatchesOut;
                }
            }
        }
        unmapPixels();
        return !camera.orbitalFlatMapEnabled || std::ranges::all_of(observedPanels, [](bool observed) {
            return observed;
        });
    };

    const auto verifyProjectionMatch = [&](std::uint32_t panelWidth, std::uint64_t revision,
                                           bool testCancelledFirstUpload) -> bool {
        const auto grid = buildGlobeTestGrid(panelWidth);
        if (!grid) {
            return false;
        }
        auto encodedMap = render::world::buildPlanetSurfaceMap(grid, revision, 1U, revision);
        if (!verifyNativeCellAreas(*grid, encodedMap, revision)) {
            return false;
        }
        encodeGlobeCellIndices(encodedMap);

        engine::camera::CameraState sphereCamera{};
        sphereCamera.orbitalDistanceUnits = 16.0f;
        sphereCamera.orbitalAzimuthRadians = 0.65f;
        sphereCamera.orbitalElevationRadians = 0.32f;

        if (testCancelledFirstUpload) {
            auto* cancelledCommands = SDL_AcquireGPUCommandBuffer(device);
            if (cancelledCommands == nullptr) {
                return false;
            }
            const bool recorded = render::world::drawThermalGlobe(
                cancelledCommands, readbackTarget.colorTexture(), pipeline, textures, storageBuffers, sphereCamera,
                aspectRatio, encodedMap.grid->planetRadiusMeters, skyLayout, std::nullopt, &encodedMap,
                engine::camera::OrbitalDiagnosticOverlayMode::CellArea, false);
            SDL_CancelGPUCommandBuffer(cancelledCommands);
            storageBuffers.finishSubmission(false);
            if (!recorded) {
                return false;
            }
        }

        std::size_t sphereChecked = 0U;
        std::size_t sphereMismatches = 0U;
        if (!verifyEncodedProjectionPixels(*grid, sphereCamera, encodedMap, 180U, 720U, 27U, 420U, 1020U, 27U, true,
                                           sphereChecked, sphereMismatches)) {
            return false;
        }
        engine::camera::CameraState flatCamera = sphereCamera;
        flatCamera.orbitalFlatMapEnabled = true;
        std::size_t flatChecked = 0U;
        std::size_t flatMismatches = 0U;
        if (!verifyEncodedProjectionPixels(*grid, flatCamera, encodedMap, 120U, 780U, 33U, 120U, 1320U, 40U, false,
                                           flatChecked, flatMismatches)) {
            return false;
        }
        const bool matched =
            sphereChecked >= 100U && sphereMismatches == 0U && flatChecked >= 150U && flatMismatches == 0U;
        std::printf(
            "[globe-storage] panelWidth=%u (%u cells, cancelRetry=%d): sphere %zu/%zu exact, flat %zu/%zu exact (%s)\n",
            panelWidth, grid->totalCellCount, testCancelledFirstUpload, sphereChecked - sphereMismatches, sphereChecked,
            flatChecked - flatMismatches, flatChecked, matched ? "PASS" : "FAIL");
        return matched;
    };

    const bool smallGridMatched = verifyProjectionMatch(21U, 1U, false);
    const bool planetCancelledRetryMatched = verifyProjectionMatch(world::planetPanelWidth, 2U, true);
    const bool backToSmallGrid = verifyProjectionMatch(21U, 3U, false);
    return smallGridMatched && planetCancelledRetryMatched && backToSmallGrid &&
           verifyDisplacedGlobe(width, height, renderAndReadback, readPixelChannels, unmapPixels);
}

} // namespace derivean::application::test
