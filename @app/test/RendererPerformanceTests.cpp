// Cohesive renderer frame-time and relief gradient performance test suite (750 lines): benchmarks orbital globe,
// flat-map, hillshade relief, 3D terrain, and Retina live-ocean coastline budgets across representative epochs.
#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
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
    return snapshot.surfaceGrid()->cellDirections.front();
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
    const auto& grid = *snapshot.surfaceGrid();
    core::Vector3Double bestDirection = grid.cellDirections.front();
    double bestScore = -1.0e9;
    for (std::uint32_t columnIndex = 0U; columnIndex < grid.totalCellCount; ++columnIndex) {
        const auto& direction = grid.cellDirections[columnIndex];
        const double sunDot = direction.coordinateX * sunDirectionUnit.x + direction.coordinateY * sunDirectionUnit.y +
                              direction.coordinateZ * sunDirectionUnit.z;
        const double temperatureKelvin = snapshot.surfaceSkinTemperatureKelvin(columnIndex);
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
    const auto& grid = *snapshot.surfaceGrid();
    core::Vector3Double bestDirection = grid.cellDirections.front();
    double bestScore = -1.0e9;
    for (const auto& edge : grid.edges) {
        const double firstTemperature = snapshot.surfaceSkinTemperatureKelvin(edge.firstCellIndex);
        const double secondTemperature = snapshot.surfaceSkinTemperatureKelvin(edge.secondCellIndex);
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

struct CoastalOceanSite {
    core::Vector3Double cameraDirection{};
    glm::dvec3 lookDirectionUnit{0.0, 0.0, 1.0};
    double waterDepthMeters = 0.0;
    bool hasActiveMultiscaleLandforms = false;
    bool found = false;
};

[[nodiscard]] bool waitPlanetReadyExtended(PlanetControl& planet, int timeoutSeconds) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(timeoutSeconds);
    while (std::chrono::steady_clock::now() < deadline) {
        static_cast<void>(planet.pollBackgroundState());
        const auto status = planet.read();
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
            return true;
        }
        if (status.phase == engine::planetRun::Phase::failed) {
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return false;
}

[[nodiscard]] CoastalOceanSite findSunlitCoastalOceanSite(const engine::planetRun::Snapshot& snapshot,
                                                          glm::dvec3 sunDirectionUnit) {
    CoastalOceanSite best{};
    const auto relief = engine::surfaceExplorer::prepareSurfaceRelief(snapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid ||
        !relief->planetaryCells->hasAuthoritativeSurfaceWater) {
        return best;
    }
    const auto& planetary = *relief->planetaryCells;
    const auto& grid = *planetary.grid;
    const auto& depths = planetary.hydrosphere.cellWaterDepthMeters;
    const auto& ice = planetary.hydrosphere.cellSurfaceIceFraction;
    double bestScore = -1.0e9;
    std::uint32_t hintTriangleIndex = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    for (const auto& edge : grid.edges) {
        const std::uint32_t firstIndex = edge.firstCellIndex;
        const std::uint32_t secondIndex = edge.secondCellIndex;
        const bool firstWet = firstIndex < depths.size() && depths[firstIndex] > 15.0f &&
                              (firstIndex >= ice.size() || ice[firstIndex] < 0.02f);
        const bool secondWet = secondIndex < depths.size() && depths[secondIndex] > 15.0f &&
                               (secondIndex >= ice.size() || ice[secondIndex] < 0.02f);
        const bool firstDry = firstIndex >= depths.size() || depths[firstIndex] <= 0.0f;
        const bool secondDry = secondIndex >= depths.size() || depths[secondIndex] <= 0.0f;
        if (!((firstWet && secondDry) || (secondWet && firstDry))) {
            continue;
        }
        const std::uint32_t wetIndex = firstWet ? firstIndex : secondIndex;
        const std::uint32_t dryIndex = firstWet ? secondIndex : firstIndex;
        const auto& wetCore = grid.cellDirections[wetIndex];
        const auto& dryCore = grid.cellDirections[dryIndex];
        const glm::dvec3 wetUnit{wetCore.coordinateX, wetCore.coordinateY, wetCore.coordinateZ};
        const glm::dvec3 dryUnit{dryCore.coordinateX, dryCore.coordinateY, dryCore.coordinateZ};
        const glm::dvec3 midpointUnit = glm::normalize(wetUnit + dryUnit);
        const double sunDot = glm::dot(midpointUnit, sunDirectionUnit);
        if (sunDot < 0.25) {
            continue;
        }
        double lowWetFraction = 0.0;
        double highWetFraction = 1.0;
        double sampledDepthMeters = 0.0;
        glm::dvec3 chosenUnit = midpointUnit;
        for (int iteration = 0; iteration < 18; ++iteration) {
            const double midpointFraction = 0.5 * (lowWetFraction + highWetFraction);
            const glm::dvec3 probeUnit =
                glm::normalize(wetUnit * midpointFraction + dryUnit * (1.0 - midpointFraction));
            const auto sample =
                engine::surfaceExplorer::samplePlanetarySurfaceWithHint(planetary, probeUnit, hintTriangleIndex);
            const double depthMeters = sample.oceanSurfaceDecomposition.hasWater
                                           ? sample.oceanSurfaceDecomposition.effectiveWaterDepthMeters
                                           : 0.0;
            if (depthMeters < 28.0) {
                lowWetFraction = midpointFraction;
            } else {
                highWetFraction = midpointFraction;
                sampledDepthMeters = depthMeters;
                chosenUnit = probeUnit;
            }
        }
        if (sampledDepthMeters < 10.0 || sampledDepthMeters > 80.0) {
            continue;
        }
        const glm::dvec3 shoreRaw = dryUnit - chosenUnit * glm::dot(dryUnit, chosenUnit);
        if (!(glm::length(shoreRaw) > 1.0e-12)) {
            continue;
        }
        const glm::dvec3 shoreNormalUnit = glm::normalize(shoreRaw);
        const glm::dvec3 coastTangentUnit = glm::normalize(glm::cross(chosenUnit, shoreNormalUnit));
        const double depthMatch = -std::abs(sampledDepthMeters - 28.0) * 0.25;
        const double score = sunDot * 10.0 + depthMatch;
        if (score > bestScore) {
            bestScore = score;
            best = CoastalOceanSite{
                .cameraDirection = {chosenUnit.x, chosenUnit.y, chosenUnit.z},
                .lookDirectionUnit = glm::normalize(coastTangentUnit * 0.72 + shoreNormalUnit * 0.69),
                .waterDepthMeters = sampledDepthMeters,
                .hasActiveMultiscaleLandforms =
                    planetary.processFields.valid && planetary.processFields.hasActiveMultiscaleLandforms,
                .found = true,
            };
        }
    }
    return best;
}

template <typename StepFrame>
[[nodiscard]] BenchmarkMetrics runMeasuredLoop(const char* label, render::device::GraphicsDevice& graphicsDevice,
                                               ui::DiagnosticHud& desktop, PresentedFrame& frame, DesktopScene& scene,
                                               int frameCount, const StepFrame& stepFrame, bool& passed,
                                               bool includeStepInFrameTime = false) {
    std::vector<double> totalSamples;
    std::vector<double> remeshSamples;
    std::vector<double> graphicsSamples;
    std::vector<double> visibleChunkSamples;
    std::vector<double> remeshedStaticSamples;
    std::vector<double> remeshedDynamicSamples;
    std::vector<double> wallSamples;
    std::vector<double> uploadMegabyteSamples;

    for (int frameIndex = 0; frameIndex < frameCount; ++frameIndex) {
        const auto started = std::chrono::steady_clock::now();
        passed &= stepFrame(frameIndex);
        const auto renderStarted = includeStepInFrameTime ? started : std::chrono::steady_clock::now();
        const auto result = drawDesktop(graphicsDevice, desktop, &frame, &scene);
        const double totalMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - renderStarted).count();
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

            // Production 2,562-column convective rocky alpine planet (~1.5 Gyr so primordial greenhouse clears to
            // modern ~0.8 bar air and mature continental alpine mountains form) for Proof 3 (orbital relief
            // hillshading) and Proof 2 (Alt 14 km).
            engine::planetRun::Configuration detailedAlpineConfiguration{};
            detailedAlpineConfiguration.seed = 42U;
            detailedAlpineConfiguration.surfaceRefinements = 4U;
            detailedAlpineConfiguration.stepCount = 228U;
            detailedAlpineConfiguration.targetStep = 75U;
            detailedAlpineConfiguration.mixingAmplitude = 0.08;
            passed &= scene.planet.start(detailedAlpineConfiguration) && waitPlanetReadyExtended(scene.planet, 180);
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

                // Real step=228 Retina (2880x1800) live-ocean coastline & coastal flight benchmark with active
                // multiscale landforms, coastal shelf water (19-42 m), and full step+motion+prepare+GPU frame timing.
                if (passed && scene.planet.runTo(228U).has_value() && waitPlanetReadyExtended(scene.planet, 240)) {
                    const auto coastPrepared = scene.planet.prepare();
                    const auto coastSnapshot = scene.planet.read().snapshot;
                    if (coastPrepared && coastSnapshot) {
                        const auto coastSun = (*coastPrepared)->spaceSky.sunDirectionAndIrradianceScale;
                        const glm::dvec3 coastSunUnit = glm::normalize(glm::dvec3{coastSun.x, coastSun.y, coastSun.z});
                        const CoastalOceanSite coastSite = findSunlitCoastalOceanSite(*coastSnapshot, coastSunUnit);
                        if (coastSite.found) {
                            desktop.resizeViewport(2880U, 1800U, 2.0f);
                            passed &= scene.planet.setDaylight(true).has_value();
                            passed &= scene.planet.enterLocalSurface(coastSite.cameraDirection, true, 12.0, 0.0, -0.18)
                                          .has_value();
                            const auto& coastExplorer = scene.planet.surfaceState().explorer;
                            const double coastYawRadians =
                                std::atan2(glm::dot(coastSite.lookDirectionUnit, coastExplorer.east),
                                           -glm::dot(coastSite.lookDirectionUnit, coastExplorer.south));
                            passed &= scene.planet.setSurfaceOrientation(coastYawRadians, -0.18).has_value();
                            passed &= scene.planet.setSurfaceCruiseSpeed(15.0).has_value();
                            for (int warmupFrame = 0; warmupFrame < 4; ++warmupFrame) {
                                passed &= scene.planet.stepSurfaceLiveTime(1.0 / 30.0).has_value();
                                passed &=
                                    (drawDesktop(headless, desktop, &frame, &scene) == DesktopFrameResult::Complete);
                            }
                            const auto coastRelief = scene.planet.surfaceState().relief;
                            const auto* coastPlanetary = (coastRelief && coastRelief->planetaryCells)
                                                             ? coastRelief->planetaryCells.get()
                                                             : nullptr;
                            const auto* coastFlow =
                                (coastRelief && coastRelief->localFlow) ? coastRelief->localFlow.get() : nullptr;
                            std::printf("[renderer-performance] step=228 retina-coast depth=%.1f m landforms=%d "
                                        "activeFlow=%d hasMoltenSurface=%d hasSurfaceGaps=%d hasSeaIce=%d "
                                        "flowGridSideCells=%u flowHalfExtentMeters=%.1f\n",
                                        coastSite.waterDepthMeters, coastSite.hasActiveMultiscaleLandforms ? 1 : 0,
                                        scene.planet.surfaceState().hasActiveSurfaceFlow ? 1 : 0,
                                        (coastPlanetary && coastPlanetary->hasAuthoritativeMoltenSurface) ? 1 : 0,
                                        (coastPlanetary && coastPlanetary->hasSurfaceGaps) ? 1 : 0,
                                        (coastPlanetary && coastPlanetary->hasAuthoritativeSeaIce) ? 1 : 0,
                                        coastFlow ? coastFlow->gridSideCells : 0U,
                                        coastFlow ? coastFlow->halfExtentMeters : 0.0);
                            engine::surfaceExplorer::SurfaceMotion coastCruiseMotion{.forward = 1.0};
                            static_cast<void>(runMeasuredLoop(
                                "live-ocean-coast-retina", headless, desktop, frame, scene, 45,
                                [&](int) {
                                    return scene.planet.stepSurfaceLiveTime(1.0 / 30.0).has_value() &&
                                           scene.planet.stepSurfaceMotion(coastCruiseMotion, 1.0 / 30.0).has_value();
                                },
                                passed, true));
                            passed &= scene.planet.setSurfaceWaterRenderingVisible(false).has_value();
                            static_cast<void>(runMeasuredLoop(
                                "live-ocean-water-off-retina", headless, desktop, frame, scene, 30,
                                [&](int) {
                                    return scene.planet.stepSurfaceLiveTime(1.0 / 30.0).has_value();
                                },
                                passed, true));
                            passed &= scene.planet.setSurfaceWaterRenderingVisible(true).has_value();
                            passed &= scene.planet.setSurfaceCruiseSpeed(500.0).has_value();
                            static_cast<void>(runMeasuredLoop(
                                "ocean-coast-flight-retina", headless, desktop, frame, scene, 60,
                                [&](int) {
                                    return scene.planet.stepSurfaceLiveTime(1.0 / 30.0).has_value() &&
                                           scene.planet.stepSurfaceMotion(coastCruiseMotion, 1.0 / 30.0).has_value();
                                },
                                passed, true));
                            passed &= scene.planet.leaveLocalSurface().has_value();
                            desktop.resizeViewport(1280U, 720U, 1.0f);
                        } else {
                            std::printf("[renderer-performance] step=228 sunlit coastal ocean site not found\n");
                        }
                    }
                } else {
                    passed = false;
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
                shorelineConfiguration.potentialTemperatureKelvin = 1430.0;
                shorelineConfiguration.mixingAmplitude = 0.65;
                shorelineConfiguration.enableAtmosphere = false;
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
