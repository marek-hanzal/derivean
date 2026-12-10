#include "GpuContractTests.hpp"
#include "OffscreenGpuReadbackTarget.hpp"
#include "thermal-globe/PreviewSpaceSkyFixture.hpp"
#include "thermal-globe/VoronoiGlobeProjectionChecks.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

bool verifyVoronoiGlobeStorage(const render::device::GraphicsDevice& graphicsDevice) {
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
        std::fprintf(stderr, "[voronoi-globe] Initialization failed: %s\n", SDL_GetError());
        return false;
    }

    const auto skyLayout = buildPreviewSpaceSkyLayout();
    const std::uint8_t* pixels = nullptr;
    double lastFrameMilliseconds = 0.0;

    const auto renderAndReadback = [&](const engine::camera::CameraState& camera,
                                       const render::world::PlanetSurfaceMap& map, bool showGrid, bool showVectors,
                                       bool showEdges) -> bool {
        auto* drawCommands = SDL_AcquireGPUCommandBuffer(device);
        if (drawCommands == nullptr) {
            return false;
        }
        if (!render::world::drawThermalGlobe(drawCommands, readbackTarget.colorTexture(), pipeline, textures,
                                             storageBuffers, camera, aspectRatio, 300.0f, 1.0f, skyLayout, std::nullopt,
                                             &map, engine::camera::OrbitalDiagnosticOverlayMode::ThermalState, showGrid,
                                             showVectors, showEdges)) {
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
        [&](const simulation::sphere::VoronoiSphereGrid& grid, const engine::camera::CameraState& camera,
            const render::world::PlanetSurfaceMap& encodedMap, std::uint32_t startRow, std::uint32_t endRow,
            std::uint32_t rowStep, std::uint32_t startColumn, std::uint32_t endColumn, std::uint32_t columnStep,
            bool skipCenterMeridian, std::size_t& checkedOut, std::size_t& mismatchesOut) -> bool {
        if (!renderAndReadback(camera, encodedMap, false, false, false)) {
            return false;
        }
        checkedOut = 0U;
        mismatchesOut = 0U;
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
                const simulation::math::Vector3Double direction{hit->x, hit->y, hit->z};
                const std::uint32_t expectedCell = simulation::sphere::locateVoronoiCell(grid, direction);
                if (!isDirectionInteriorToVoronoiCell(grid, direction, expectedCell)) {
                    continue;
                }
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
        return true;
    };

    const auto verifySubdivisionExactMatch = [&](std::uint32_t subdivisionLevel, std::uint64_t revision,
                                                 bool testCancelledFirstUpload) -> bool {
        const auto grid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
            subdivisionLevel, simulation::postImpact::surfaceRadiusMeters);
        const auto encodedMap = buildIndexEncodedGlobeMap(grid, revision);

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
                aspectRatio, 300.0f, 1.0f, skyLayout, std::nullopt, &encodedMap,
                engine::camera::OrbitalDiagnosticOverlayMode::ThermalState, false, false, false);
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
            "[voronoi-globe] level=%u (%u cells, cancelRetry=%d): sphere %zu/%zu exact, flat %zu/%zu exact (%s)\n",
            subdivisionLevel, grid->totalCellCount, testCancelledFirstUpload, sphereChecked - sphereMismatches,
            sphereChecked, flatChecked - flatMismatches, flatChecked, matched ? "PASS" : "FAIL");
        return matched;
    };

    const bool coarseMatched =
        verifySubdivisionExactMatch(simulation::sphere::coarsePostImpactSubdivisionLevel, 1U, false);
    const bool standardMatched =
        verifySubdivisionExactMatch(simulation::sphere::standardPlanetarySubdivisionLevel, 2U, false);
    const bool backToCoarse =
        verifySubdivisionExactMatch(simulation::sphere::coarsePostImpactSubdivisionLevel, 3U, false);
    const bool highDetailCancelledRetryMatched =
        verifySubdivisionExactMatch(simulation::sphere::highDetailPlanetarySubdivisionLevel, 4U, true);

    const auto standardGrid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::standardPlanetarySubdivisionLevel, simulation::postImpact::surfaceRadiusMeters);
    const auto highDetailGrid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::highDetailPlanetarySubdivisionLevel, simulation::postImpact::surfaceRadiusMeters);
    render::world::PlanetSurfaceMap projectedStandardMap{};
    const bool projectionValid = verifyProjectedMapAndGradientContracts(standardGrid, projectedStandardMap);

    const auto cooling = simulation::postImpact::evaluatePostImpactPlanetCooling(0.0);
    if (!cooling) {
        return false;
    }
    const auto relief =
        engine::surfaceExplorer::buildRegionalSurfaceRelief(*cooling, simulation::postImpact::surfaceRadiusMeters);
    const auto projectedHighDetailMap =
        render::world::buildProjectedPlanetSurfaceMap(highDetailGrid, *cooling, relief, 102U);
    engine::camera::CameraState timingCamera{};
    timingCamera.orbitalDistanceUnits = 16.0f;
    if (!renderAndReadback(timingCamera, projectedStandardMap, true, true, true)) {
        return false;
    }
    unmapPixels();
    if (!renderAndReadback(timingCamera, projectedStandardMap, true, true, true)) {
        return false;
    }
    const double standardAllOverlaysMilliseconds = lastFrameMilliseconds;
    unmapPixels();
    if (!renderAndReadback(timingCamera, projectedHighDetailMap, true, true, true)) {
        return false;
    }
    unmapPixels();
    if (!renderAndReadback(timingCamera, projectedHighDetailMap, true, true, true)) {
        return false;
    }
    const double highDetailAllOverlaysMilliseconds = lastFrameMilliseconds;
    unmapPixels();

    const auto overlayMap = buildSyntheticSingleCellOverlayMap(standardGrid, 200U);
    const auto& focusDirection = standardGrid->cellDirections[0U];

    const auto countOverlayPixels = [&](const engine::camera::CameraState& camera, int& arrowPixelsOut,
                                        int& edgePixelsOut) -> bool {
        if (!renderAndReadback(camera, overlayMap, false, false, false)) {
            return false;
        }
        const auto baselineCenter = readPixelChannels(width / 2U + 12U, height / 2U);
        unmapPixels();
        arrowPixelsOut = 0;
        if (!renderAndReadback(camera, overlayMap, false, true, false)) {
            return false;
        }
        for (std::uint32_t row = height / 2U - 28U; row <= height / 2U + 28U; ++row) {
            for (std::uint32_t column = width / 2U - 36U; column <= width / 2U + 36U; ++column) {
                if (std::abs(static_cast<int>(column) - static_cast<int>(width / 2U)) <= 3) {
                    continue;
                }
                const auto channels = readPixelChannels(column, row);
                if (channels[0] > baselineCenter[0] + 100 && channels[1] > baselineCenter[1] + 100) {
                    ++arrowPixelsOut;
                }
            }
        }
        unmapPixels();
        edgePixelsOut = 0;
        if (!renderAndReadback(camera, overlayMap, false, false, true)) {
            return false;
        }
        for (std::uint32_t row = height / 2U - 140U; row <= height / 2U + 140U; ++row) {
            for (std::uint32_t column = width / 2U - 140U; column <= width / 2U + 140U; ++column) {
                if (std::abs(static_cast<int>(column) - static_cast<int>(width / 2U)) <= 3) {
                    continue;
                }
                const auto channels = readPixelChannels(column, row);
                if (channels[0] > 180 && channels[1] > 130 && channels[2] < 100) {
                    ++edgePixelsOut;
                }
            }
        }
        unmapPixels();
        return true;
    };

    engine::camera::CameraState sphereZoomCamera{};
    sphereZoomCamera.orbitalDistanceUnits = 12.2f;
    sphereZoomCamera.orbitalAzimuthRadians =
        static_cast<float>(std::atan2(focusDirection.coordinateZ, focusDirection.coordinateX));
    sphereZoomCamera.orbitalElevationRadians =
        static_cast<float>(std::asin(std::clamp(focusDirection.coordinateY, -1.0, 1.0)));
    engine::camera::CameraState flatZoomCamera = sphereZoomCamera;
    flatZoomCamera.orbitalFlatMapEnabled = true;
    flatZoomCamera.orbitalFlatZoom = 3.0f;
    flatZoomCamera.orbitalFlatCenterLonRadians = -sphereZoomCamera.orbitalAzimuthRadians;
    flatZoomCamera.orbitalFlatCenterLatRadians = sphereZoomCamera.orbitalElevationRadians;

    int sphereArrowPixels = 0, sphereEdgePixels = 0, flatArrowPixels = 0, flatEdgePixels = 0;
    if (!countOverlayPixels(sphereZoomCamera, sphereArrowPixels, sphereEdgePixels) ||
        !countOverlayPixels(flatZoomCamera, flatArrowPixels, flatEdgePixels)) {
        return false;
    }
    const bool overlaysRendered =
        sphereArrowPixels >= 20 && sphereEdgePixels >= 80 && flatArrowPixels >= 20 && flatEdgePixels >= 80;
    const bool performanceHealthy = standardAllOverlaysMilliseconds < 16.0 && highDetailAllOverlaysMilliseconds < 16.0;
    const bool passed = coarseMatched && standardMatched && backToCoarse && highDetailCancelledRetryMatched &&
                        projectionValid && overlaysRendered && performanceHealthy;
    std::printf("[voronoi-globe-overlays] sphere(vec=%d edge=%d) flat(vec=%d edge=%d) | allOverlays level4=%.2f ms "
                "level5=%.2f ms (%s)\n",
                sphereArrowPixels, sphereEdgePixels, flatArrowPixels, flatEdgePixels, standardAllOverlaysMilliseconds,
                highDetailAllOverlaysMilliseconds, passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
