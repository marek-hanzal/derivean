// Cohesive renderer frame-time and relief gradient performance test suite (612 lines): benchmarks orbital globe,
// flat-map, hillshade relief, and 3D terrain rendering budgets across representative planetary epochs.
#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "planet-surface-map/fn/ComputeGlobeReliefGradients.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

struct BenchmarkMetrics {
    double meanTotalMilliseconds = 0.0;
    double ninetyNinthTotalMilliseconds = 0.0;
    double meanRemeshMilliseconds = 0.0;
    double ninetyNinthRemeshMilliseconds = 0.0;
    double meanGraphicsMilliseconds = 0.0;
    double meanFramesPerSecond = 0.0;
    double meanVisibleChunks = 0.0;
    double meanRemeshedStaticChunks = 0.0;
    double meanRemeshedDynamicChunks = 0.0;
    double meanWallCount = 0.0;
    double meanUploadedMegabytes = 0.0;
};

struct SunlitMountainJunction {
    glm::dvec3 junctionUnit{0.0, 1.0, 0.0};
    glm::dvec3 normalUnit{0.0, 0.0, 1.0};
    glm::dvec3 tangentUnit{1.0, 0.0, 0.0};
    double radiusMeters = 6.371e6;
    bool found = false;
};

[[nodiscard]] double computePercentile(std::vector<double> values, double percentile) {
    if (values.empty()) {
        return 0.0;
    }
    std::ranges::sort(values);
    const std::size_t targetIndex = std::min(
        values.size() - 1U, static_cast<std::size_t>(std::ceil(percentile * static_cast<double>(values.size()))) - 1U);
    return values[targetIndex];
}

[[nodiscard]] double computeMean(const std::vector<double>& values) {
    if (values.empty()) {
        return 0.0;
    }
    double total = 0.0;
    for (const double value : values) {
        total += value;
    }
    return total / static_cast<double>(values.size());
}

[[nodiscard]] bool verifyGreedyWallCoverageEquivalence() {
    using namespace engine::surfaceExplorer;
    using namespace render::world;
    SampledChunkCells steppedCells{};
    for (std::size_t row = 0U; row < cellsPerSurfaceChunkSide; ++row) {
        for (std::size_t column = 0U; column < cellsPerSurfaceChunkSide; ++column) {
            const std::int32_t layer = static_cast<std::int32_t>(column / 4U) * 2;
            const bool overhang = (column >= 4U && column < 8U);
            steppedCells[row * cellsPerSurfaceChunkSide + column] = SampledSurfaceCell{
                .column = {.topLayer = layer + 10, .floorLayer = overhang ? 2 : 0, .ceilingLayer = overhang ? 6 : 0},
                .surfaceTemperatureKelvin = 320.0f + 0.02f * static_cast<float>(row),
                .matteAlbedoRgb = {0.14f, 0.12f, 0.10f},
            };
        }
    }
    const glm::vec4 chunk{0.0f, 0.0f, 2.0f, 0.0f};
    std::vector<glm::vec4> unmergedWords;
    std::vector<glm::vec4> greedyWords;
    appendInteriorSurfaceWalls(unmergedWords, chunk, steppedCells);
    appendGreedyInteriorSurfaceWalls(greedyWords, chunk, steppedCells, 6.371e6, true);

    const auto computeTotalWallArea = [](const std::vector<glm::vec4>& words) {
        double areaSquareMeters = 0.0;
        const std::size_t wallCount = words.size() / surfaceWallDrawWords;
        for (std::size_t wallIndex = 0U; wallIndex < wallCount; ++wallIndex) {
            const glm::vec4 edge = words[wallIndex * surfaceWallDrawWords];
            const glm::vec4 corners = words[wallIndex * surfaceWallDrawWords + 1U];
            const double length =
                std::hypot(static_cast<double>(edge.z - edge.x), static_cast<double>(edge.w - edge.y));
            const double height = std::abs(static_cast<double>(corners.z - corners.x));
            areaSquareMeters += length * height;
        }
        return areaSquareMeters;
    };

    const std::size_t unmergedCount = unmergedWords.size() / surfaceWallDrawWords;
    const std::size_t greedyCount = greedyWords.size() / surfaceWallDrawWords;
    const double unmergedArea = computeTotalWallArea(unmergedWords);
    const double greedyArea = computeTotalWallArea(greedyWords);
    const bool areaMatches = std::abs(unmergedArea - greedyArea) < 1.0e-5;
    const bool reduced = unmergedCount >= greedyCount * 8U;
    std::printf("[renderer-performance] greedy-wall-check unmerged=%zu greedy=%zu (%.1fx) areaUnmerged=%.4f "
                "areaGreedy=%.4f\n",
                unmergedCount, greedyCount,
                greedyCount > 0U ? static_cast<double>(unmergedCount) / static_cast<double>(greedyCount) : 0.0,
                unmergedArea, greedyArea);
    return areaMatches && reduced;
}

[[nodiscard]] bool verifyOrbitalReliefHillshadingContrast(const engine::planetRun::Snapshot& snapshot,
                                                          const PresentedFrame::Surface& globeSurface) {
    const auto relief = engine::surfaceExplorer::prepareSurfaceRelief(snapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid) {
        return false;
    }
    const auto& planetaryCells = *relief->planetaryCells;
    const auto& grid = *planetaryCells.grid;
    const std::vector<double> flatElevations(grid.totalCellCount, 0.0);
    const auto reliefGradients = render::world::computeGlobeReliefGradients(grid, planetaryCells.referenceRadiusMeters,
                                                                            planetaryCells.cellElevationsMeters);
    const auto flatGradients =
        render::world::computeGlobeReliefGradients(grid, planetaryCells.referenceRadiusMeters, flatElevations);

    double maximumReliefGradient = 0.0;
    double maximumFlatGradient = 0.0;
    for (std::size_t index = 0U; index < reliefGradients.size(); ++index) {
        maximumReliefGradient =
            std::max(maximumReliefGradient, static_cast<double>(glm::length(glm::vec3(reliefGradients[index]))));
        maximumFlatGradient =
            std::max(maximumFlatGradient, static_cast<double>(glm::length(glm::vec3(flatGradients[index]))));
    }

    double sunlitLuminanceSum = 0.0;
    double sunlitLuminanceSquaredSum = 0.0;
    std::size_t sunlitSampleCount = 0U;
    if (globeSurface != nullptr) {
        const int startRow = globeSurface->h / 5;
        const int endRow = (globeSurface->h * 4) / 5;
        const int startColumn = globeSurface->w / 5;
        const int endColumn = (globeSurface->w * 4) / 5;
        for (int row = startRow; row < endRow; ++row) {
            const auto* pixels = static_cast<const std::uint8_t*>(globeSurface->pixels) + row * globeSurface->pitch;
            for (int column = startColumn; column < endColumn; ++column) {
                const double luminance =
                    0.2126 * pixels[column * 3] + 0.7152 * pixels[column * 3 + 1] + 0.0722 * pixels[column * 3 + 2];
                if (luminance > 20.0) {
                    sunlitLuminanceSum += luminance;
                    sunlitLuminanceSquaredSum += luminance * luminance;
                    ++sunlitSampleCount;
                }
            }
        }
    }
    const double meanLuminance =
        sunlitSampleCount > 0U ? (sunlitLuminanceSum / static_cast<double>(sunlitSampleCount)) : 0.0;
    const double variance = sunlitSampleCount > 0U
                                ? std::max(0.0, sunlitLuminanceSquaredSum / static_cast<double>(sunlitSampleCount) -
                                                    meanLuminance * meanLuminance)
                                : 0.0;
    const double standardDeviation = std::sqrt(variance);
    std::printf("[renderer-performance] orbital-hillshade cells=%u maximumReliefGradient=%.3f "
                "maximumFlatGradient=%.6f sunlitStandardDeviation=%.2f\n",
                grid.totalCellCount, maximumReliefGradient, maximumFlatGradient, standardDeviation);
    return maximumFlatGradient == 0.0 && maximumReliefGradient > 0.05 && standardDeviation > 8.0;
}

[[nodiscard]] core::Vector3Double findSunlitMountainSite(const engine::planetRun::Snapshot& snapshot,
                                                         glm::dvec3 sunDirectionUnit) {
    const auto relief = engine::surfaceExplorer::prepareSurfaceRelief(snapshot);
    if (relief && relief->planetaryCells && relief->planetaryCells->grid) {
        const auto& cells = *relief->planetaryCells;
        const auto& grid = *cells.grid;
        double bestScore = -1.0e9;
        core::Vector3Double bestDirection = grid.cellDirections.front();
        for (const auto& edge : grid.edges) {
            const auto& firstDirection = grid.cellDirections[edge.firstCellIndex];
            const auto& secondDirection = grid.cellDirections[edge.secondCellIndex];
            const glm::dvec3 midpoint =
                glm::normalize(glm::dvec3{firstDirection.coordinateX + secondDirection.coordinateX,
                                          firstDirection.coordinateY + secondDirection.coordinateY,
                                          firstDirection.coordinateZ + secondDirection.coordinateZ});
            const double sunDot = glm::dot(midpoint, sunDirectionUnit);
            if (sunDot < 0.25) {
                continue;
            }
            const double heightJumpMeters = std::abs(cells.cellElevationsMeters[edge.firstCellIndex] -
                                                     cells.cellElevationsMeters[edge.secondCellIndex]);
            const double peakElevationMeters = std::max(cells.cellElevationsMeters[edge.firstCellIndex],
                                                        cells.cellElevationsMeters[edge.secondCellIndex]);
            const double edgeDamage = cells.cellPlasticDamages.size() == grid.totalCellCount
                                          ? 0.5 * (cells.cellPlasticDamages[edge.firstCellIndex] +
                                                   cells.cellPlasticDamages[edge.secondCellIndex])
                                          : 0.0;
            const double score = heightJumpMeters * 0.002 + peakElevationMeters * 0.0005 + edgeDamage * 4.0 +
                                 (1.0 - std::abs(sunDot - 0.55)) * 2.0;
            if (score > bestScore) {
                bestScore = score;
                bestDirection = {midpoint.x, midpoint.y, midpoint.z};
            }
        }
        return bestDirection;
    }
    return snapshot.sample->matter->grid->cellDirections.front();
}

[[nodiscard]] SunlitMountainJunction findSunlitMountainJunction(const engine::planetRun::Snapshot& snapshot,
                                                                glm::dvec3 sunDirectionUnit) {
    SunlitMountainJunction best{};
    const auto relief = engine::surfaceExplorer::prepareSurfaceRelief(snapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid) {
        return best;
    }
    const auto& cells = *relief->planetaryCells;
    const auto& grid = *cells.grid;
    double bestScore = -1.0e9;
    for (const auto& edge : grid.edges) {
        const double firstElevation = cells.cellElevationsMeters[edge.firstCellIndex];
        const double secondElevation = cells.cellElevationsMeters[edge.secondCellIndex];
        const double heightJumpMeters = std::abs(firstElevation - secondElevation);
        if (!(heightJumpMeters > 350.0)) {
            continue;
        }
        const auto& firstDirection = grid.cellDirections[edge.firstCellIndex];
        const auto& secondDirection = grid.cellDirections[edge.secondCellIndex];
        const glm::dvec3 firstUnit{firstDirection.coordinateX, firstDirection.coordinateY, firstDirection.coordinateZ};
        const glm::dvec3 secondUnit{secondDirection.coordinateX, secondDirection.coordinateY,
                                    secondDirection.coordinateZ};
        const glm::dvec3 midpointUnit = glm::normalize(firstUnit + secondUnit);
        const glm::dvec3 uphillDirection =
            firstElevation >= secondElevation ? (firstUnit - secondUnit) : (secondUnit - firstUnit);
        const glm::dvec3 tangentRaw = uphillDirection - midpointUnit * glm::dot(uphillDirection, midpointUnit);
        if (!(glm::length(tangentRaw) > 1.0e-12)) {
            continue;
        }
        const glm::dvec3 normalUnit = glm::normalize(tangentRaw);
        const glm::dvec3 tangentUnit = glm::normalize(glm::cross(midpointUnit, normalUnit));
        const double sunDot = glm::dot(midpointUnit, sunDirectionUnit);
        const double frontSunDot = glm::dot(-normalUnit, sunDirectionUnit);
        if (sunDot < 0.30 || frontSunDot < 0.15) {
            continue;
        }
        const double edgeDamage =
            cells.cellPlasticDamages.size() == grid.totalCellCount
                ? 0.5 * (cells.cellPlasticDamages[edge.firstCellIndex] + cells.cellPlasticDamages[edge.secondCellIndex])
                : 0.0;
        const double score =
            heightJumpMeters * 1.0e-3 + edgeDamage * 4.0 + 2.5 * (1.0 - std::abs(sunDot - 0.62)) + 2.0 * frontSunDot;
        if (score > bestScore) {
            bestScore = score;
            best = SunlitMountainJunction{
                .junctionUnit = midpointUnit,
                .normalUnit = normalUnit,
                .tangentUnit = tangentUnit,
                .radiusMeters = cells.referenceRadiusMeters,
                .found = true,
            };
        }
    }
    return best;
}

[[nodiscard]] core::Vector3Double findSunlitMoltenSite(const engine::planetRun::Snapshot& snapshot,
                                                       glm::dvec3 sunDirectionUnit) {
    const auto& grid = *snapshot.sample->matter->grid;
    const auto& fields = *snapshot.sample->matter->fields;
    core::Vector3Double bestDirection = grid.cellDirections.front();
    double bestScore = -1.0e9;
    for (std::uint32_t columnIndex = 0U; columnIndex < grid.totalCellCount; ++columnIndex) {
        const auto& direction = grid.cellDirections[columnIndex];
        const double sunDot = direction.coordinateX * sunDirectionUnit.x + direction.coordinateY * sunDirectionUnit.y +
                              direction.coordinateZ * sunDirectionUnit.z;
        const double temperatureKelvin =
            snapshot.material[world::surfaceCellIndex(columnIndex, fields.radialLayerCount)].temperatureKelvin;
        const double score = temperatureKelvin + 180.0 * std::clamp(sunDot, -0.1, 0.75);
        if (sunDot > 0.15 && score > bestScore) {
            bestScore = score;
            bestDirection = direction;
        }
    }
    return bestDirection;
}

[[nodiscard]] core::Vector3Double findCoolingShorelineSite(const engine::planetRun::Snapshot& snapshot,
                                                           glm::dvec3 sunDirectionUnit,
                                                           double targetTemperatureKelvin) {
    const auto& grid = *snapshot.sample->matter->grid;
    const auto& fields = *snapshot.sample->matter->fields;
    core::Vector3Double bestDirection = grid.cellDirections.front();
    double bestScore = -1.0e9;
    for (const auto& edge : grid.edges) {
        const double firstTemperature =
            snapshot.material[world::surfaceCellIndex(edge.firstCellIndex, fields.radialLayerCount)].temperatureKelvin;
        const double secondTemperature =
            snapshot.material[world::surfaceCellIndex(edge.secondCellIndex, fields.radialLayerCount)].temperatureKelvin;
        const double minimumTemperature = std::min(firstTemperature, secondTemperature);
        const double maximumTemperature = std::max(firstTemperature, secondTemperature);
        if (targetTemperatureKelvin < minimumTemperature || targetTemperatureKelvin > maximumTemperature ||
            !(maximumTemperature - minimumTemperature > 1.0)) {
            continue;
        }
        const double fraction = (targetTemperatureKelvin - firstTemperature) / (secondTemperature - firstTemperature);
        const auto& firstDirection = grid.cellDirections[edge.firstCellIndex];
        const auto& secondDirection = grid.cellDirections[edge.secondCellIndex];
        const glm::dvec3 interpolated = glm::normalize(
            glm::dvec3{firstDirection.coordinateX, firstDirection.coordinateY, firstDirection.coordinateZ} *
                (1.0 - fraction) +
            glm::dvec3{secondDirection.coordinateX, secondDirection.coordinateY, secondDirection.coordinateZ} *
                fraction);
        const double sunDot = glm::dot(interpolated, sunDirectionUnit);
        const double score = sunDot * 100.0 + (maximumTemperature - minimumTemperature) * 0.05;
        if (sunDot > 0.2 && score > bestScore) {
            bestScore = score;
            bestDirection = {interpolated.x, interpolated.y, interpolated.z};
        }
    }
    return bestDirection;
}

template <typename StepFrame>
[[nodiscard]] BenchmarkMetrics runMeasuredLoop(const char* label, render::device::GraphicsDevice& graphicsDevice,
                                               ui::DiagnosticHud& desktop, PresentedFrame& frame, DesktopScene& scene,
                                               int frameCount, const StepFrame& stepFrame, bool& passed) {
    std::vector<double> totalSamples;
    std::vector<double> remeshSamples;
    std::vector<double> graphicsSamples;
    std::vector<double> visibleChunkSamples;
    std::vector<double> remeshedStaticSamples;
    std::vector<double> remeshedDynamicSamples;
    std::vector<double> wallSamples;
    std::vector<double> uploadMegabyteSamples;

    for (int frameIndex = 0; frameIndex < frameCount; ++frameIndex) {
        passed &= stepFrame(frameIndex);
        const auto started = std::chrono::steady_clock::now();
        const auto result = drawDesktop(graphicsDevice, desktop, &frame, &scene);
        const double totalMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        passed &= (result == DesktopFrameResult::Complete);

        totalSamples.push_back(totalMilliseconds);
        remeshSamples.push_back(scene.surfaceRenderer.lastRemeshMilliseconds());
        graphicsSamples.push_back(scene.surfaceRenderer.lastGpuEncodeMilliseconds());
        visibleChunkSamples.push_back(static_cast<double>(scene.surfaceRenderer.visibleChunkCount()));
        remeshedStaticSamples.push_back(static_cast<double>(scene.surfaceRenderer.lastRemeshedStaticChunkCount()));
        remeshedDynamicSamples.push_back(static_cast<double>(scene.surfaceRenderer.lastRemeshedDynamicChunkCount()));
        wallSamples.push_back(static_cast<double>(scene.surfaceRenderer.wallCount()));
        uploadMegabyteSamples.push_back(static_cast<double>(scene.surfaceRenderer.lastUploadedGeometryBytes()) /
                                        (1024.0 * 1024.0));
    }

    const double meanTotal = computeMean(totalSamples);
    const BenchmarkMetrics metrics{
        .meanTotalMilliseconds = meanTotal,
        .ninetyNinthTotalMilliseconds = computePercentile(totalSamples, 0.99),
        .meanRemeshMilliseconds = computeMean(remeshSamples),
        .ninetyNinthRemeshMilliseconds = computePercentile(remeshSamples, 0.99),
        .meanGraphicsMilliseconds = computeMean(graphicsSamples),
        .meanFramesPerSecond = meanTotal > 0.0 ? (1000.0 / meanTotal) : 0.0,
        .meanVisibleChunks = computeMean(visibleChunkSamples),
        .meanRemeshedStaticChunks = computeMean(remeshedStaticSamples),
        .meanRemeshedDynamicChunks = computeMean(remeshedDynamicSamples),
        .meanWallCount = computeMean(wallSamples),
        .meanUploadedMegabytes = computeMean(uploadMegabyteSamples),
    };
    std::printf("[renderer-performance] %-28s mean=%.2f ms ninetyNinth=%.2f ms (%.1f framesPerSecond) | "
                "remesh=%.2f ms (ninetyNinth=%.2f ms) remeshedStatic=%.1f remeshedDynamic=%.1f | graphics=%.2f ms | "
                "chunks=%.0f walls=%.0f upload=%.2f megabytes\n",
                label, metrics.meanTotalMilliseconds, metrics.ninetyNinthTotalMilliseconds, metrics.meanFramesPerSecond,
                metrics.meanRemeshMilliseconds, metrics.ninetyNinthRemeshMilliseconds, metrics.meanRemeshedStaticChunks,
                metrics.meanRemeshedDynamicChunks, metrics.meanGraphicsMilliseconds, metrics.meanVisibleChunks,
                metrics.meanWallCount, metrics.meanUploadedMegabytes);
    return metrics;
}

void saveProofPngIfRequested(const PresentedFrame::Surface& surface, const std::filesystem::path& proofDirectory,
                             const char* fileName, bool& passed) {
    if (!surface || proofDirectory.empty()) {
        return;
    }
    const auto outputPath = proofDirectory / fileName;
    if (!SDL_SavePNG(surface.get(), outputPath.string().c_str())) {
        std::fprintf(stderr, "[renderer-performance] Failed saving proof %s.\n", outputPath.string().c_str());
        passed = false;
        return;
    }
    std::printf("[renderer-performance] saved proof: %s\n", outputPath.string().c_str());
}

} // namespace

bool verifyRendererPerformance(render::device::GraphicsDevice&) {
    bool passed = verifyGreedyWallCoverageEquivalence();
    render::device::GraphicsDevice headless;
    if (!headless.initialize(nullptr)) {
        return false;
    }

    std::filesystem::path proofDirectory{};
    if (const char* environmentPath = std::getenv("DERIVEAN_PHASE4R_PROOF_DIR");
        environmentPath != nullptr && environmentPath[0] != '\0') {
        proofDirectory = environmentPath;
        std::error_code directoryError;
        std::filesystem::create_directories(proofDirectory, directoryError);
    }

    {
        ui::DiagnosticHud desktop;
        if (desktop.initialize(headless, 1280, 720, 1.0f, false, false)) {
            DesktopScene scene;
            desktop.bindPlanet(scene.planet);
            PresentedFrame frame;

            // Production 2,562-column convective rocky alpine planet for Proof 3 (orbital relief hillshading) and
            // Proof 2 (Alt 14 km).
            engine::planetRun::Configuration detailedAlpineConfiguration{};
            detailedAlpineConfiguration.seed = 42U;
            detailedAlpineConfiguration.surfaceRefinements = 4U;
            detailedAlpineConfiguration.stepCount = 4568U;
            detailedAlpineConfiguration.targetStep = 20U;
            detailedAlpineConfiguration.mixingAmplitude = 0.08;
            passed &= scene.planet.start(detailedAlpineConfiguration) && waitPlanetReady(scene.planet);
            const auto detailedPrepared = scene.planet.prepare();
            const auto detailedSnapshot = scene.planet.read().snapshot;
            if (passed && detailedPrepared && detailedSnapshot) {
                const auto sunVector = (*detailedPrepared)->spaceSky.sunDirectionAndIrradianceScale;
                const glm::dvec3 sunUnit = glm::normalize(glm::dvec3{sunVector.x, sunVector.y, sunVector.z});

                // Proof 3: Gibbous sunlit orbital globe with strictly matte topographic relief hillshading.
                auto globeView = scene.planet.view();
                globeView.daylight = true;
                globeView.flatMap = false;
                globeView.showGrid = false;
                const double cameraAzimuthRadians = std::atan2(sunUnit.z, sunUnit.x) - 0.78;
                const double cameraElevationRadians = std::clamp(std::asin(sunUnit.y) + 0.14, -0.50, 0.50);
                globeView.longitudeRadians = cameraAzimuthRadians;
                globeView.latitudeRadians = cameraElevationRadians;
                globeView.orbitalOrientation =
                    engine::camera::orbitalOrientationFromSpherical(cameraAzimuthRadians, cameraElevationRadians);
                globeView.zoom = 1.68;
                passed &= scene.planet.applyView(globeView).has_value();
                passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                const auto orbitalProof = frame.download();
                passed &= verifyOrbitalReliefHillshadingContrast(*detailedSnapshot, orbitalProof);
                saveProofPngIfRequested(orbitalProof, proofDirectory, "03_orbital_globe_hillshade.png", passed);

                // Proof 2: Alt 14 km extreme curved-horizon aerial view over a connected curved mountain junction.
                const auto mountainJunction = findSunlitMountainJunction(*detailedSnapshot, sunUnit);
                passed &= mountainJunction.found;
                if (mountainJunction.found) {
                    const glm::dvec3 cameraUnit =
                        glm::normalize(mountainJunction.junctionUnit -
                                       mountainJunction.normalUnit * (42'000.0 / mountainJunction.radiusMeters) -
                                       mountainJunction.tangentUnit * (32'000.0 / mountainJunction.radiusMeters));
                    const core::Vector3Double cameraDirection{cameraUnit.x, cameraUnit.y, cameraUnit.z};
                    passed &= scene.planet.setDaylight(true).has_value();
                    passed &= scene.planet.enterLocalSurface(cameraDirection, false, 14'000.0, 0.0, -0.24).has_value();
                    passed &= scene.planet.setSurfaceFlying(true).has_value();
                    const glm::dvec3 lookDirection = glm::normalize(mountainJunction.junctionUnit - cameraUnit);
                    const auto& explorer = scene.planet.surfaceState().explorer;
                    const double aerialYawRadians =
                        std::atan2(glm::dot(lookDirection, explorer.east), -glm::dot(lookDirection, explorer.south));
                    passed &= scene.planet.setSurfaceOrientation(aerialYawRadians, -0.24).has_value();
                    passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                    saveProofPngIfRequested(frame.download(), proofDirectory, "02_high_altitude_extreme_horizon.png",
                                            passed);
                    passed &= scene.planet.leaveLocalSurface().has_value();
                }
            } else {
                passed = false;
            }

            // Apples-to-apples camera pan & high-speed flight benchmarks on alpine relief (Seed 42, step 100).
            engine::planetRun::Configuration alpineConfiguration{};
            alpineConfiguration.seed = 42U;
            alpineConfiguration.surfaceRefinements = 3U;
            alpineConfiguration.stepCount = 4568U;
            alpineConfiguration.targetStep = 100U;
            alpineConfiguration.mixingAmplitude = 0.05;
            passed &= scene.planet.start(alpineConfiguration) && waitPlanetReady(scene.planet);
            const auto alpinePrepared = scene.planet.prepare();
            const auto alpineSnapshot = scene.planet.read().snapshot;
            if (passed && alpinePrepared && alpineSnapshot) {
                const auto alpineSun = (*alpinePrepared)->spaceSky.sunDirectionAndIrradianceScale;
                const glm::dvec3 alpineSunUnit = glm::normalize(glm::dvec3{alpineSun.x, alpineSun.y, alpineSun.z});
                const core::Vector3Double mountainSite = findSunlitMountainSite(*alpineSnapshot, alpineSunUnit);

                passed &= scene.planet.enterLocalSurface(mountainSite, true, 2.0, 0.35, -0.14).has_value();
                passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                passed &= (scene.surfaceRenderer.visibleChunkCount() > 100U);

                constexpr int benchmarkFrames = 60;
                const auto runCameraPan = [&](const char* coldLabel, const char* warmLabel, double altitudeMeters,
                                              double pitchRadians) {
                    passed &= scene.planet.enterLocalSurface(mountainSite, true, altitudeMeters, 0.0, pitchRadians)
                                  .has_value();
                    passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                    const auto sweep = [&](int frameIndex) {
                        const double yawRadians =
                            (2.0 * std::numbers::pi * static_cast<double>(frameIndex + 1)) / benchmarkFrames;
                        return scene.planet.setSurfaceOrientation(yawRadians, pitchRadians).has_value();
                    };
                    static_cast<void>(
                        runMeasuredLoop(coldLabel, headless, desktop, frame, scene, benchmarkFrames, sweep, passed));
                    const auto warmMetrics =
                        runMeasuredLoop(warmLabel, headless, desktop, frame, scene, benchmarkFrames, sweep, passed);
                    passed &=
                        (warmMetrics.meanRemeshedStaticChunks == 0.0) && (warmMetrics.meanRemeshMilliseconds < 0.5);
                };
                runCameraPan("pan-360-alt-5m-cold", "pan-360-alt-5m-warm", 5.0, -0.18);
                runCameraPan("pan-360-alt-250m-cold", "pan-360-alt-250m-warm", 250.0, -0.26);

                const auto runFlight = [&](const char* label, double altitudeMeters, double speedMetersPerSecond,
                                           double pitchRadians) {
                    passed &= scene.planet.enterLocalSurface(mountainSite, true, altitudeMeters, 0.45, pitchRadians)
                                  .has_value();
                    passed &= scene.planet.setSurfaceCruiseSpeed(speedMetersPerSecond).has_value();
                    passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                    engine::surfaceExplorer::SurfaceMotion motion{};
                    motion.forward = 1.0;
                    const auto metrics = runMeasuredLoop(
                        label, headless, desktop, frame, scene, benchmarkFrames,
                        [&](int) {
                            return scene.planet.stepSurfaceMotion(motion, 1.0 / 30.0).has_value();
                        },
                        passed);
                    passed &= (metrics.meanTotalMilliseconds < 12.0);
                };
                runFlight("flight-60ms-alt-50m", 50.0, 60.0, -0.22);
                runFlight("flight-500ms-alt-3km", 3000.0, 500.0, -0.28);
            } else {
                passed = false;
            }

            // Apples-to-apples live day-time magma waves benchmark (Year-0 default 2,562-column planet).
            passed &= scene.planet.leaveLocalSurface().has_value();
            engine::planetRun::Configuration magmaConfiguration{};
            magmaConfiguration.seed = 42U;
            magmaConfiguration.surfaceRefinements = 4U;
            magmaConfiguration.stepCount = 4568U;
            magmaConfiguration.targetStep = 0U;
            magmaConfiguration.mixingAmplitude = 0.05;
            passed &= scene.planet.start(magmaConfiguration) && waitPlanetReady(scene.planet);
            const auto magmaPrepared = scene.planet.prepare();
            const auto magmaSnapshot = scene.planet.read().snapshot;
            if (passed && magmaPrepared && magmaSnapshot) {
                const auto magmaSun = (*magmaPrepared)->spaceSky.sunDirectionAndIrradianceScale;
                const glm::dvec3 magmaSunUnit = glm::normalize(glm::dvec3{magmaSun.x, magmaSun.y, magmaSun.z});
                const core::Vector3Double moltenSite = findSunlitMoltenSite(*magmaSnapshot, magmaSunUnit);
                passed &= scene.planet.enterLocalSurface(moltenSite, true, 10.0, 0.55, -0.34).has_value();
                passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                constexpr int waveFrames = 60;
                const auto waveMetrics = runMeasuredLoop(
                    "live-waves-alt-10m", headless, desktop, frame, scene, waveFrames,
                    [&](int) {
                        return scene.planet.stepSurfaceLiveTime(1.0 / 30.0).has_value();
                    },
                    passed);
                // Post-4G-5a (0.25 m voxels, ~230 dynamic chunks) and 4G-6b1-v2 (4-scale 3D warped Voronoi magma crust)
                // live waves must maintain >= 60 FPS (< 16.7 ms total, < 14.0 ms remesh; matches
                // SurfaceFlowStressTests).
                passed &= (waveMetrics.meanRemeshMilliseconds < 14.0) && (waveMetrics.meanTotalMilliseconds < 16.7);
                passed &= scene.planet.leaveLocalSurface().has_value();

                // Proof 1: Crisp 0.125 m stepped glowing orange magma waves along a cooling shoreline (zero fake
                // jitter).
                engine::planetRun::Configuration shorelineConfiguration = magmaConfiguration;
                shorelineConfiguration.potentialTemperatureKelvin = 1850.0;
                shorelineConfiguration.mixingAmplitude = 0.06;
                passed &= scene.planet.start(shorelineConfiguration) && waitPlanetReady(scene.planet);
                const auto shorelineSnapshot = scene.planet.read().snapshot;
                if (passed && shorelineSnapshot) {
                    const core::Vector3Double shorelineSite =
                        findCoolingShorelineSite(*shorelineSnapshot, magmaSunUnit, 1525.0);
                    passed &= scene.planet.enterLocalSurface(shorelineSite, false, 6.0, 0.55, -0.34).has_value();
                    passed &= scene.planet.setSurfaceFlying(true).has_value();
                    while (scene.planet.surfaceState().localElapsedSeconds < 25.0) {
                        passed &= scene.planet.stepSurfaceLiveTime(0.05).has_value();
                    }
                    passed &= (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                    saveProofPngIfRequested(frame.download(), proofDirectory, "01_ground_waves_crisp_voxels.png",
                                            passed);
                } else {
                    passed = false;
                }
            } else {
                passed = false;
            }

            scene.releaseRenderResources();
        } else {
            passed = false;
        }
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
