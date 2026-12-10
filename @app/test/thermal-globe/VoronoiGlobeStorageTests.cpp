// 454 lines. Cohesive offscreen Metal GPU verification suite for scalable SCVT storage buffers, cancelled-submit recovery, projection overlays, and 1440x900 frame timing.
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-surface-map/fn/BuildProjectedPlanetSurfaceMap.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "regional-surface-relief/fn/BuildRegionalSurfaceRelief.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "thermal-globe/PreviewSpaceSkyFixture.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <memory>

namespace derivean::application::test {
namespace {

[[nodiscard]] render::world::PlanetSurfaceMap buildIndexEncodedMap(
    std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> grid,
    std::uint64_t visualRevision
) {
    render::world::PlanetSurfaceMap map{};
    map.grid = std::move(grid);
    map.visualRevision = visualRevision;
    const std::size_t cellCount = map.grid->totalCellCount;
    map.emissionColors.assign(cellCount, glm::vec4{0.0f, 0.0f, 0.0f, 1.0f});
    map.temperature.values.assign(cellCount, 0.0);
    map.temperature.colors.resize(cellCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        map.temperature.colors[cellIndex] = glm::vec4{
            static_cast<float>(cellIndex & 0xFFU) / 255.0f,
            static_cast<float>((cellIndex >> 8U) & 0xFFU) / 255.0f,
            static_cast<float>((cellIndex >> 16U) & 0xFFU) / 255.0f,
            1.0f,
        };
    }
    map.tangentVectorsAndStrengths.assign(cellCount, glm::vec4{0.0f});
    map.edgeOverlayColorsAndWeights.assign(map.grid->edges.size(), glm::vec4{0.0f});
    return map;
}

[[nodiscard]] bool isInteriorToVoronoiCell(
    const simulation::sphere::VoronoiSphereGrid& grid,
    const simulation::math::Vector3Double& direction,
    std::uint32_t cellIndex
) noexcept {
    const auto& center = grid.cellDirections[cellIndex];
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t neighborIndex =
            edge.firstCellIndex == cellIndex ? edge.secondCellIndex : edge.firstCellIndex;
        const auto bisector = simulation::math::subtractVectors(center, grid.cellDirections[neighborIndex]);
        const double bisectorLength = simulation::math::computeVectorLength(bisector);
        if (bisectorLength <= 0.0) continue;
        const double signedSineDistance = simulation::math::computeDotProduct(direction, bisector) / bisectorLength;
        if (signedSineDistance < 2.0e-3) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyProjectedMapAndGradientContracts(
    const std::shared_ptr<const simulation::sphere::VoronoiSphereGrid>& standardGrid,
    render::world::PlanetSurfaceMap& projectedStandardOut
) {
    const auto cooling = simulation::postImpact::evaluatePostImpactPlanetCooling(0.0);
    if (!cooling) return false;
    auto loadedCooling = *cooling;
    const auto& coarseGrid = simulation::postImpact::postImpactPlanetGrid();
    loadedCooling.lidBoundaryLoads[0] = {2.0, 0.0, 6.0e6, 12.0e6, 210.0};
    const auto relief = engine::surfaceExplorer::buildRegionalSurfaceRelief(
        loadedCooling, simulation::postImpact::surfaceRadiusMeters);

    // Distinct 42-cell grid (0 Lloyd iterations) must keep its own topology instead of swapping to default grid.
    const auto unrelaxedCoarseGrid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::coarsePostImpactSubdivisionLevel, simulation::postImpact::surfaceRadiusMeters, 0U);
    const auto unrelaxedProjected = render::world::buildProjectedPlanetSurfaceMap(
        unrelaxedCoarseGrid, loadedCooling, relief, 100U);
    const bool keepsDistinctCoarseGrid = unrelaxedProjected.grid.get() == unrelaxedCoarseGrid.get() &&
        unrelaxedProjected.grid.get() != &coarseGrid;

    const auto started = std::chrono::steady_clock::now();
    projectedStandardOut = render::world::buildProjectedPlanetSurfaceMap(standardGrid, loadedCooling, relief, 101U);
    const double projectionMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();

    std::size_t activeGradientVectors = 0U;
    std::size_t alignedGradientVectors = 0U;
    for (std::size_t cellIndex = 0U; cellIndex < standardGrid->totalCellCount; ++cellIndex) {
        const glm::vec4 vector = projectedStandardOut.tangentVectorsAndStrengths[cellIndex];
        if (vector.w <= 0.0f) continue;
        ++activeGradientVectors;
        const simulation::math::Vector3Double gradientDirection{vector.x, vector.y, vector.z};
        double hottestNeighborDifference = 0.0;
        double weightedAlignment = 0.0;
        const std::uint8_t neighborCount = standardGrid->cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = standardGrid->cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = standardGrid->edges[edgeIndex];
            const bool isFirst = edge.firstCellIndex == cellIndex;
            const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
            const auto& outward = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
            const double temperatureDrop =
                projectedStandardOut.temperature.values[cellIndex] - projectedStandardOut.temperature.values[neighborIndex];
            hottestNeighborDifference += std::abs(temperatureDrop);
            weightedAlignment += temperatureDrop * simulation::math::computeDotProduct(gradientDirection, outward);
        }
        if (hottestNeighborDifference > 0.0 && weightedAlignment > 0.0) {
            ++alignedGradientVectors;
        }
    }
    std::size_t activeOverlayEdges = 0U;
    for (const glm::vec4& edgeStyle : projectedStandardOut.edgeOverlayColorsAndWeights) {
        if (edgeStyle.w > 0.0f) ++activeOverlayEdges;
    }
    const std::uint32_t loadedRegion = coarseGrid.edges[0].firstCellIndex;
    const bool preservesAuthoritativeLidLoad = loadedRegion < projectedStandardOut.strongestLidLoads.size() &&
        projectedStandardOut.strongestLidLoads[loadedRegion].has_value();

    const bool passed = keepsDistinctCoarseGrid && preservesAuthoritativeLidLoad &&
        activeGradientVectors > 500U && alignedGradientVectors == activeGradientVectors &&
        activeOverlayEdges > 50U;
    std::printf("[voronoi-globe-projection] distinct42=%d lidLoad=%d vectors=%zu/%zu edges=%zu project=%.2f ms (%s)\n",
        keepsDistinctCoarseGrid, preservesAuthoritativeLidLoad, alignedGradientVectors,
        activeGradientVectors, activeOverlayEdges, projectionMilliseconds, passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace

bool verifyVoronoiGlobeStorage(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr std::uint32_t width = 1440U;
    constexpr std::uint32_t height = 900U;
    constexpr float aspectRatio = static_cast<float>(width) / static_cast<float>(height);
    auto* const device = graphicsDevice.deviceHandle();
    auto* const pipeline = render::world::acquireThermalGlobePipeline(graphicsDevice);
    render::world::SpaceSkyTextures textures;
    render::world::ThermalGlobeStorageBuffers storageBuffers;
    if (pipeline == nullptr || !textures.initialize(graphicsDevice) || !storageBuffers.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[voronoi-globe] Initialization failed: %s\n", SDL_GetError());
        return false;
    }

    const SDL_GPUTextureCreateInfo colorInformation{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = graphicsDevice.swapchainFormat(),
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
        .width = width,
        .height = height,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    const auto releaseTexture = [device](SDL_GPUTexture* texture) { SDL_ReleaseGPUTexture(device, texture); };
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> color(
        SDL_CreateGPUTexture(device, &colorInformation), releaseTexture);
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, width * height * 4U, 0U};
    const auto releaseBuffer = [device](SDL_GPUTransferBuffer* transfer) { SDL_ReleaseGPUTransferBuffer(device, transfer); };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseBuffer)> download(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseBuffer);
    if (!color || !download) return false;

    const auto skyLayout = buildPreviewSpaceSkyLayout();
    const bool blueFirst = graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
        graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB;
    const std::uint8_t* pixels = nullptr;
    double lastFrameMilliseconds = 0.0;

    const auto renderAndReadback = [&](
        const engine::camera::CameraState& camera,
        const render::world::PlanetSurfaceMap& map,
        bool showGrid,
        bool showVectors,
        bool showEdges
    ) -> bool {
        auto* drawCommands = SDL_AcquireGPUCommandBuffer(device);
        if (drawCommands == nullptr) return false;
        if (!render::world::drawThermalGlobe(
                drawCommands, color.get(), pipeline, textures, storageBuffers, camera,
                aspectRatio, 300.0f, 1.0f, skyLayout, std::nullopt, &map,
                engine::camera::OrbitalDiagnosticOverlayMode::ThermalState,
                showGrid, showVectors, showEdges)) {
            SDL_CancelGPUCommandBuffer(drawCommands);
            storageBuffers.finishSubmission(false);
            return false;
        }
        const auto started = std::chrono::steady_clock::now();
        auto* drawFence = SDL_SubmitGPUCommandBufferAndAcquireFence(drawCommands);
        storageBuffers.finishSubmission(drawFence != nullptr);
        if (drawFence == nullptr) return false;
        const bool drawn = SDL_WaitForGPUFences(device, true, &drawFence, 1U);
        lastFrameMilliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        SDL_ReleaseGPUFence(device, drawFence);
        if (!drawn) return false;

        auto* copyCommands = SDL_AcquireGPUCommandBuffer(device);
        auto* copyPass = copyCommands != nullptr ? SDL_BeginGPUCopyPass(copyCommands) : nullptr;
        if (copyPass == nullptr) {
            if (copyCommands != nullptr) SDL_CancelGPUCommandBuffer(copyCommands);
            return false;
        }
        const SDL_GPUTextureRegion source{.texture = color.get(), .w = width, .h = height, .d = 1U};
        const SDL_GPUTextureTransferInfo destination{
            .transfer_buffer = download.get(),
            .pixels_per_row = width,
            .rows_per_layer = height,
        };
        SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
        SDL_EndGPUCopyPass(copyPass);
        auto* copyFence = SDL_SubmitGPUCommandBufferAndAcquireFence(copyCommands);
        if (copyFence == nullptr) return false;
        const bool copied = SDL_WaitForGPUFences(device, true, &copyFence, 1U);
        SDL_ReleaseGPUFence(device, copyFence);
        pixels = copied ? static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, download.get(), false)) : nullptr;
        return pixels != nullptr;
    };
    const auto unmapPixels = [&] { SDL_UnmapGPUTransferBuffer(device, download.get()); };
    const auto readPixelChannels = [&](std::uint32_t column, std::uint32_t row) -> std::array<int, 3> {
        const auto* pixel = pixels + (row * width + column) * 4U;
        return {pixel[blueFirst ? 2 : 0], pixel[1], pixel[blueFirst ? 0 : 2]};
    };

    const auto verifySubdivisionExactMatch = [&](
        std::uint32_t subdivisionLevel,
        std::uint64_t revision,
        bool testCancelledFirstUpload
    ) -> bool {
        const auto grid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
            subdivisionLevel, simulation::postImpact::surfaceRadiusMeters);
        const auto encodedMap = buildIndexEncodedMap(grid, revision);

        engine::camera::CameraState sphereCamera{};
        sphereCamera.orbitalDistanceUnits = 16.0f;
        sphereCamera.orbitalAzimuthRadians = 0.65f;
        sphereCamera.orbitalElevationRadians = 0.32f;

        if (testCancelledFirstUpload) {
            auto* cancelledCommands = SDL_AcquireGPUCommandBuffer(device);
            if (cancelledCommands == nullptr) return false;
            const bool recorded = render::world::drawThermalGlobe(
                cancelledCommands, color.get(), pipeline, textures, storageBuffers, sphereCamera,
                aspectRatio, 300.0f, 1.0f, skyLayout, std::nullopt, &encodedMap,
                engine::camera::OrbitalDiagnosticOverlayMode::ThermalState, false, false, false);
            SDL_CancelGPUCommandBuffer(cancelledCommands);
            storageBuffers.finishSubmission(false);
            if (!recorded) return false;
        }

        if (!renderAndReadback(sphereCamera, encodedMap, false, false, false)) return false;
        std::size_t sphereChecked = 0U;
        std::size_t sphereMismatches = 0U;
        for (std::uint32_t row = 180U; row <= 720U; row += 27U) {
            for (std::uint32_t column = 420U; column <= 1020U; column += 27U) {
                if (std::abs(static_cast<int>(column) - static_cast<int>(width / 2U)) <= 5) continue;
                const glm::vec2 normalizedPointer{
                    (static_cast<float>(column) + 0.5f) / static_cast<float>(width),
                    (static_cast<float>(row) + 0.5f) / static_cast<float>(height),
                };
                const auto hit = engine::surfaceExplorer::pickSurfaceDestination(sphereCamera, normalizedPointer, aspectRatio);
                if (!hit) continue;
                const simulation::math::Vector3Double direction{hit->x, hit->y, hit->z};
                const std::uint32_t expectedCell = simulation::sphere::locateVoronoiCell(*grid, direction);
                if (!isInteriorToVoronoiCell(*grid, direction, expectedCell)) continue;
                const auto channels = readPixelChannels(column, row);
                const std::uint32_t renderedCellIndex = static_cast<std::uint32_t>(channels[0]) |
                    (static_cast<std::uint32_t>(channels[1]) << 8U) |
                    (static_cast<std::uint32_t>(channels[2]) << 16U);
                ++sphereChecked;
                if (renderedCellIndex != expectedCell) ++sphereMismatches;
            }
        }
        unmapPixels();

        engine::camera::CameraState flatCamera = sphereCamera;
        flatCamera.orbitalFlatMapEnabled = true;
        if (!renderAndReadback(flatCamera, encodedMap, false, false, false)) return false;
        std::size_t flatChecked = 0U;
        std::size_t flatMismatches = 0U;
        for (std::uint32_t row = 120U; row <= 780U; row += 33U) {
            for (std::uint32_t column = 120U; column <= 1320U; column += 40U) {
                const glm::vec2 normalizedPointer{
                    (static_cast<float>(column) + 0.5f) / static_cast<float>(width),
                    (static_cast<float>(row) + 0.5f) / static_cast<float>(height),
                };
                const auto hit = engine::surfaceExplorer::pickSurfaceDestination(flatCamera, normalizedPointer, aspectRatio);
                if (!hit) continue;
                const simulation::math::Vector3Double direction{hit->x, hit->y, hit->z};
                const std::uint32_t expectedCell = simulation::sphere::locateVoronoiCell(*grid, direction);
                if (!isInteriorToVoronoiCell(*grid, direction, expectedCell)) continue;
                const auto channels = readPixelChannels(column, row);
                const std::uint32_t renderedCellIndex = static_cast<std::uint32_t>(channels[0]) |
                    (static_cast<std::uint32_t>(channels[1]) << 8U) |
                    (static_cast<std::uint32_t>(channels[2]) << 16U);
                ++flatChecked;
                if (renderedCellIndex != expectedCell) ++flatMismatches;
            }
        }
        unmapPixels();

        const bool matched = sphereChecked >= 100U && sphereMismatches == 0U &&
            flatChecked >= 150U && flatMismatches == 0U;
        std::printf("[voronoi-globe] level=%u (%u cells, cancelRetry=%d): sphere %zu/%zu exact, flat %zu/%zu exact (%s)\n",
            subdivisionLevel, grid->totalCellCount, testCancelledFirstUpload,
            sphereChecked - sphereMismatches, sphereChecked,
            flatChecked - flatMismatches, flatChecked, matched ? "PASS" : "FAIL");
        return matched;
    };

    // Start on 42 cells, then test 2,562 cells, then grow 42 -> 10,242 with a cancelled first submission.
    const bool coarseMatched = verifySubdivisionExactMatch(
        simulation::sphere::coarsePostImpactSubdivisionLevel, 1U, false);
    const bool standardMatched = verifySubdivisionExactMatch(
        simulation::sphere::standardPlanetarySubdivisionLevel, 2U, false);
    const bool backToCoarse = verifySubdivisionExactMatch(
        simulation::sphere::coarsePostImpactSubdivisionLevel, 3U, false);
    const bool highDetailCancelledRetryMatched = verifySubdivisionExactMatch(
        simulation::sphere::highDetailPlanetarySubdivisionLevel, 4U, true);

    const auto standardGrid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::standardPlanetarySubdivisionLevel, simulation::postImpact::surfaceRadiusMeters);
    const auto highDetailGrid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::highDetailPlanetarySubdivisionLevel, simulation::postImpact::surfaceRadiusMeters);
    render::world::PlanetSurfaceMap projectedStandardMap{};
    const bool projectionValid = verifyProjectedMapAndGradientContracts(standardGrid, projectedStandardMap);

    // Measure steady-state 1440x900 GPU frame timing with grid + vectors + edges all enabled.
    const auto cooling = simulation::postImpact::evaluatePostImpactPlanetCooling(0.0);
    if (!cooling) return false;
    const auto relief = engine::surfaceExplorer::buildRegionalSurfaceRelief(
        *cooling, simulation::postImpact::surfaceRadiusMeters);
    const auto projectedHighDetailMap = render::world::buildProjectedPlanetSurfaceMap(
        highDetailGrid, *cooling, relief, 102U);
    engine::camera::CameraState timingCamera{};
    timingCamera.orbitalDistanceUnits = 16.0f;
    if (!renderAndReadback(timingCamera, projectedStandardMap, true, true, true)) return false;
    unmapPixels();
    if (!renderAndReadback(timingCamera, projectedStandardMap, true, true, true)) return false;
    const double standardAllOverlaysMilliseconds = lastFrameMilliseconds;
    unmapPixels();
    if (!renderAndReadback(timingCamera, projectedHighDetailMap, true, true, true)) return false;
    unmapPixels();
    if (!renderAndReadback(timingCamera, projectedHighDetailMap, true, true, true)) return false;
    const double highDetailAllOverlaysMilliseconds = lastFrameMilliseconds;
    unmapPixels();

    // Verify vector arrow and Voronoi edge overlays on BOTH 3D sphere (valid distance >= 11.8) and flat map.
    render::world::PlanetSurfaceMap overlayMap{};
    overlayMap.grid = standardGrid;
    overlayMap.visualRevision = 200U;
    overlayMap.emissionColors.assign(standardGrid->totalCellCount, glm::vec4{0.0f, 0.0f, 0.0f, 1.0f});
    overlayMap.temperature.values.assign(standardGrid->totalCellCount, 280.0);
    overlayMap.temperature.colors.assign(standardGrid->totalCellCount, glm::vec4{0.12f, 0.16f, 0.24f, 1.0f});
    overlayMap.tangentVectorsAndStrengths.assign(standardGrid->totalCellCount, glm::vec4{0.0f});
    overlayMap.edgeOverlayColorsAndWeights.assign(standardGrid->edges.size(), glm::vec4{0.0f});

    const auto& focusDirection = standardGrid->cellDirections[0U];
    const auto& focusEast = standardGrid->cellEastTangents[0U];
    overlayMap.tangentVectorsAndStrengths[0U] = glm::vec4{
        static_cast<float>(focusEast.coordinateX),
        static_cast<float>(focusEast.coordinateY),
        static_cast<float>(focusEast.coordinateZ),
        1.0f,
    };
    const std::uint8_t focusNeighbors = standardGrid->cellPolygonVertexCounts[0U];
    for (std::uint8_t slot = 0U; slot < focusNeighbors; ++slot) {
        const std::uint32_t edgeIndex = standardGrid->cellIncidentEdgeIndices[0U][slot];
        overlayMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{1.0f, 0.80f, 0.20f, 1.5f};
    }

    const auto countOverlayPixels = [&](const engine::camera::CameraState& camera, int& arrowPixelsOut, int& edgePixelsOut) -> bool {
        if (!renderAndReadback(camera, overlayMap, false, false, false)) return false;
        const auto baselineCenter = readPixelChannels(width / 2U + 12U, height / 2U);
        unmapPixels();

        arrowPixelsOut = 0;
        if (!renderAndReadback(camera, overlayMap, false, true, false)) return false;
        for (std::uint32_t row = height / 2U - 28U; row <= height / 2U + 28U; ++row) {
            for (std::uint32_t column = width / 2U - 36U; column <= width / 2U + 36U; ++column) {
                if (std::abs(static_cast<int>(column) - static_cast<int>(width / 2U)) <= 3) continue;
                const auto channels = readPixelChannels(column, row);
                if (channels[0] > baselineCenter[0] + 100 && channels[1] > baselineCenter[1] + 100) {
                    ++arrowPixelsOut;
                }
            }
        }
        unmapPixels();

        edgePixelsOut = 0;
        if (!renderAndReadback(camera, overlayMap, false, false, true)) return false;
        for (std::uint32_t row = height / 2U - 140U; row <= height / 2U + 140U; ++row) {
            for (std::uint32_t column = width / 2U - 140U; column <= width / 2U + 140U; ++column) {
                if (std::abs(static_cast<int>(column) - static_cast<int>(width / 2U)) <= 3) continue;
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

    int sphereArrowPixels = 0;
    int sphereEdgePixels = 0;
    int flatArrowPixels = 0;
    int flatEdgePixels = 0;
    if (!countOverlayPixels(sphereZoomCamera, sphereArrowPixels, sphereEdgePixels) ||
        !countOverlayPixels(flatZoomCamera, flatArrowPixels, flatEdgePixels)) {
        return false;
    }

    const bool overlaysRendered = sphereArrowPixels >= 20 && sphereEdgePixels >= 80 &&
        flatArrowPixels >= 20 && flatEdgePixels >= 80;
    const bool performanceHealthy = standardAllOverlaysMilliseconds < 16.0 && highDetailAllOverlaysMilliseconds < 16.0;
    const bool passed = coarseMatched && standardMatched && backToCoarse &&
        highDetailCancelledRetryMatched && projectionValid && overlaysRendered && performanceHealthy;
    std::printf("[voronoi-globe-overlays] sphere(vec=%d edge=%d) flat(vec=%d edge=%d) | allOverlays level4=%.2f ms level5=%.2f ms (%s)\n",
        sphereArrowPixels, sphereEdgePixels, flatArrowPixels, flatEdgePixels,
        standardAllOverlaysMilliseconds, highDetailAllOverlaysMilliseconds, passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
