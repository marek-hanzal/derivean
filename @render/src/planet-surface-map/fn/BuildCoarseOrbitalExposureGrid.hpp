#pragma once

#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::render::world {

constexpr std::uint32_t orbitalExposureGridLongitudeBins = 32U;
constexpr std::uint32_t orbitalExposureGridSineLatitudeBins = 16U;

// Precomputes an area-weighted equal-solid-angle (longitude x sin(latitude)) coarse radiance table ONCE when
// PlanetSurfaceMap is built. Eliminates single-cell volcanic hotspot aliasing and drag/pan exposure strobing
// while preserving exact spherical energy conservation across arbitrary L=5..L=7 resolutions.
[[nodiscard]] inline std::vector<glm::vec2> buildCoarseOrbitalExposureGrid(
    const derivean::world::voronoiSphere::VoronoiSphereGrid& grid,
    std::span<const glm::vec4> naturalAlbedoAndTemperature, core::WorkQueue* workQueue = nullptr) {
    constexpr std::size_t totalBins =
        static_cast<std::size_t>(orbitalExposureGridLongitudeBins) * orbitalExposureGridSineLatitudeBins;
    constexpr std::size_t exposureCellChunkSize = 4096U;
    const std::size_t cellCount = std::min<std::size_t>(grid.totalCellCount, naturalAlbedoAndTemperature.size());
    constexpr double inverseTwoPi = 0.5 / std::numbers::pi;

    struct ChunkExposureBins {
        std::array<double, totalBins> albedoWeightedSums{};
        std::array<double, totalBins> emissionWeightedSums{};
        std::array<double, totalBins> solidAngleSums{};
    };

    const std::size_t chunkCount =
        cellCount == 0U ? 0U : ((cellCount + exposureCellChunkSize - 1U) / exposureCellChunkSize);
    std::vector<ChunkExposureBins> chunkBins(chunkCount);
    const auto accumulateChunk = [&](std::size_t chunkIndex) noexcept {
        auto& bins = chunkBins[chunkIndex];
        const std::size_t beginCell = chunkIndex * exposureCellChunkSize;
        const std::size_t endCell = std::min(beginCell + exposureCellChunkSize, cellCount);
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const auto& direction = grid.cellDirections[cellIndex];
            const double solidAngle =
                cellIndex < grid.cellSolidAnglesSteradians.size() ? grid.cellSolidAnglesSteradians[cellIndex] : 1.0;
            if (!(solidAngle > 0.0)) {
                continue;
            }
            const double longitudeRadians = std::atan2(-direction.coordinateZ, direction.coordinateX);
            const double wrappedLongitude =
                longitudeRadians < 0.0 ? (longitudeRadians + 2.0 * std::numbers::pi) : longitudeRadians;
            const std::uint32_t longitudeBin = std::min(
                orbitalExposureGridLongitudeBins - 1U,
                static_cast<std::uint32_t>(wrappedLongitude * inverseTwoPi * orbitalExposureGridLongitudeBins));
            const double sineLatitudeUnit = std::clamp(0.5 * (direction.coordinateY + 1.0), 0.0, 1.0);
            const std::uint32_t latitudeBin =
                std::min(orbitalExposureGridSineLatitudeBins - 1U,
                         static_cast<std::uint32_t>(sineLatitudeUnit * orbitalExposureGridSineLatitudeBins));
            const std::size_t binIndex =
                static_cast<std::size_t>(latitudeBin) * orbitalExposureGridLongitudeBins + longitudeBin;

            const glm::vec4 record = naturalAlbedoAndTemperature[cellIndex];
            const double albedoLuminance = computeRec709LinearLuminance({record.x, record.y, record.z});
            const double emissionLuminance = computePhysicalBlackbodyLinearLuminance(static_cast<double>(record.w));
            bins.albedoWeightedSums[binIndex] += solidAngle * albedoLuminance;
            bins.emissionWeightedSums[binIndex] += solidAngle * emissionLuminance;
            bins.solidAngleSums[binIndex] += solidAngle;
        }
    };

    if (workQueue == nullptr || chunkCount <= 1U) {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            accumulateChunk(chunkIndex);
        }
    } else {
        workQueue->runBatch(chunkCount, accumulateChunk);
    }

    std::array<double, totalBins> albedoWeightedSums{};
    std::array<double, totalBins> emissionWeightedSums{};
    std::array<double, totalBins> solidAngleSums{};
    for (const auto& bins : chunkBins) {
        for (std::size_t binIndex = 0U; binIndex < totalBins; ++binIndex) {
            albedoWeightedSums[binIndex] += bins.albedoWeightedSums[binIndex];
            emissionWeightedSums[binIndex] += bins.emissionWeightedSums[binIndex];
            solidAngleSums[binIndex] += bins.solidAngleSums[binIndex];
        }
    }

    std::vector<glm::vec2> gridValues(totalBins, glm::vec2{0.0f, 0.0f});
    for (std::size_t binIndex = 0U; binIndex < totalBins; ++binIndex) {
        if (solidAngleSums[binIndex] > 0.0) {
            const double inverseArea = 1.0 / solidAngleSums[binIndex];
            gridValues[binIndex] = glm::vec2{
                static_cast<float>(albedoWeightedSums[binIndex] * inverseArea),
                static_cast<float>(emissionWeightedSums[binIndex] * inverseArea),
            };
        }
    }
    return gridValues;
}

} // namespace derivean::render::world
