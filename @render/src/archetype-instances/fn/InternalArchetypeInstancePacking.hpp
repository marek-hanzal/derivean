#pragma once

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/fn/InternalArchetypeInstanceSupport.hpp"
#include "archetype-instances/schema/ArchetypeInstanceGpuRecord.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "terrain-archetypes/schema/ArchetypeInstanceRecord.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::archetypeInstances::detail {

[[nodiscard]] inline bool projectWorldPositionToChartCoordinates(
    const core::Vector3Double& worldPositionMeters, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    double planetRadiusMeters, double& chartEastMetersOut, double& chartSouthMetersOut,
    double& radialElevationMetersOut) noexcept {
    if (!core::finitePosition(worldPositionMeters) || !(planetRadiusMeters > 0.0)) {
        return false;
    }
    const glm::dvec3 worldPoint{
        worldPositionMeters.coordinateX,
        worldPositionMeters.coordinateY,
        worldPositionMeters.coordinateZ,
    };
    const double dotEast = glm::dot(worldPoint, explorer.east);
    const double dotUp = glm::dot(worldPoint, explorer.up);
    const double dotSouth = glm::dot(worldPoint, explorer.south);
    if (!std::isfinite(dotEast) || !std::isfinite(dotUp) || !std::isfinite(dotSouth) || !(dotUp > 1.0e-3)) {
        return false;
    }
    chartEastMetersOut = planetRadiusMeters * (dotEast / dotUp);
    chartSouthMetersOut = planetRadiusMeters * (dotSouth / dotUp);
    radialElevationMetersOut = glm::length(worldPoint) - planetRadiusMeters;
    return std::isfinite(chartEastMetersOut) && std::isfinite(chartSouthMetersOut) &&
           std::isfinite(radialElevationMetersOut);
}

[[nodiscard]] inline glm::vec3 resolveChartAlignedInstanceNormal(
    const core::Vector3Double& recordNormalWorldUnit, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    double chartEastMeters, double chartSouthMeters, double planetRadiusMeters, const glm::vec3& terrainChartNormalUnit,
    std::uint16_t categoryCode) noexcept {
    glm::vec3 resolvedNormal = terrainChartNormalUnit;
    if (core::finitePosition(recordNormalWorldUnit) && core::computeVectorLength(recordNormalWorldUnit) > 1.0e-6) {
        const glm::dvec3 normalizedWorld = glm::normalize(glm::dvec3{
            recordNormalWorldUnit.coordinateX,
            recordNormalWorldUnit.coordinateY,
            recordNormalWorldUnit.coordinateZ,
        });
        const glm::dvec3 explorerBasisNormal{
            glm::dot(normalizedWorld, explorer.east),
            glm::dot(normalizedWorld, explorer.up),
            glm::dot(normalizedWorld, explorer.south),
        };
        const glm::dvec3 outwardChart = glm::normalize(
            glm::dvec3{chartEastMeters / planetRadiusMeters, 1.0, chartSouthMeters / planetRadiusMeters});
        const glm::dvec3 eastTangentChart = glm::normalize(glm::dvec3{1.0, 0.0, 0.0} - outwardChart * outwardChart.x);
        const glm::dvec3 southTangentChart = glm::normalize(glm::cross(eastTangentChart, outwardChart));
        const glm::vec3 recordChartNormal = glm::normalize(glm::vec3{
            static_cast<float>(glm::dot(explorerBasisNormal, eastTangentChart)),
            static_cast<float>(glm::dot(explorerBasisNormal, outwardChart)),
            static_cast<float>(glm::dot(explorerBasisNormal, southTangentChart)),
        });
        if (recordChartNormal.y < 0.999f && recordChartNormal.y >= archetypeInstanceMinimumSupportNormalUp) {
            resolvedNormal = recordChartNormal;
        }
    }
    const float slopeWeight = isArchetypeInstanceDoubleSidedCategory(categoryCode)
                                  ? archetypeInstanceVegetationSlopeAlignmentWeight
                                  : archetypeInstanceRockSlopeAlignmentWeight;
    const glm::vec3 blendedNormal = glm::mix(glm::vec3{0.0f, 1.0f, 0.0f}, resolvedNormal, slopeWeight);
    const float length = glm::length(blendedNormal);
    return length > 1.0e-5f ? (blendedNormal / length) : glm::vec3{0.0f, 1.0f, 0.0f};
}

[[nodiscard]] inline ArchetypeInstanceGpuRecord buildPackedGpuInstanceRecord(
    const engine::terrainArchetypes::ArchetypeInstanceRecord& sourceRecord, double chartEastMeters,
    double chartSouthMeters, double elevationMeters, const glm::vec3& chartNormalUnit) noexcept {
    const bool isVegetation = isArchetypeInstanceDoubleSidedCategory(sourceRecord.categoryCode);
    const float fadeStartMeters = isVegetation ? archetypeInstanceVegetationFadeStartDistanceMeters
                                               : archetypeInstanceRockFadeStartDistanceMeters;
    const float fadeEndMeters =
        isVegetation ? archetypeInstanceVegetationFadeEndDistanceMeters : archetypeInstanceRockFadeEndDistanceMeters;
    const float safeScaleMeters =
        (std::isfinite(sourceRecord.scaleMeters) && sourceRecord.scaleMeters > 0.0f) ? sourceRecord.scaleMeters : 0.0f;
    const float safeYawRadians = std::isfinite(sourceRecord.yawRadians) ? sourceRecord.yawRadians : 0.0f;
    const float safeRoughness =
        std::isfinite(sourceRecord.roughness) ? std::clamp(sourceRecord.roughness, 0.08f, 0.98f) : 0.80f;
    const float safeTemperatureKelvin =
        std::isfinite(sourceRecord.temperatureKelvin) ? std::max(sourceRecord.temperatureKelvin, 0.0f) : 288.15f;
    const glm::vec3 safeAlbedo{
        std::isfinite(sourceRecord.linearAlbedoRgb.r) ? std::clamp(sourceRecord.linearAlbedoRgb.r, 0.0f, 1.0f) : 0.42f,
        std::isfinite(sourceRecord.linearAlbedoRgb.g) ? std::clamp(sourceRecord.linearAlbedoRgb.g, 0.0f, 1.0f) : 0.42f,
        std::isfinite(sourceRecord.linearAlbedoRgb.b) ? std::clamp(sourceRecord.linearAlbedoRgb.b, 0.0f, 1.0f) : 0.42f,
    };
    return ArchetypeInstanceGpuRecord{
        .chartPositionElevationAndScale = {static_cast<float>(chartEastMeters), static_cast<float>(elevationMeters),
                                           static_cast<float>(chartSouthMeters), safeScaleMeters},
        .surfaceNormalAndYaw = {chartNormalUnit.x, chartNormalUnit.y, chartNormalUnit.z, safeYawRadians},
        .linearAlbedoAndRoughness = {safeAlbedo.r, safeAlbedo.g, safeAlbedo.b, safeRoughness},
        .temperatureSeedAndFadeParameters =
            {
                safeTemperatureKelvin,
                packArchetypeInstanceCategoryAndSeed(sourceRecord.categoryCode, sourceRecord.deterministicSeed),
                fadeStartMeters,
                fadeEndMeters,
            },
    };
}

inline void finalizeBucketedTileInstances(
    const std::array<std::vector<ArchetypeInstanceGpuRecord>, archetypeInstanceCategoryCount>& perCategoryRecords,
    CompiledTileArchetypeInstances& compiledOut) {
    compiledOut.clear();
    std::size_t totalRecordCount = 0U;
    for (const auto& categoryList : perCategoryRecords) {
        totalRecordCount += categoryList.size();
    }
    if (totalRecordCount == 0U) {
        return;
    }
    static std::atomic<std::uint64_t> nextContentSerial{0U};
    compiledOut.records.reserve(totalRecordCount);
    std::uint32_t runningOffset = 0U;
    for (std::size_t categoryIndex = 0U; categoryIndex < archetypeInstanceCategoryCount; ++categoryIndex) {
        const auto& categoryList = perCategoryRecords[categoryIndex];
        compiledOut.categoryOffsets[categoryIndex] = runningOffset;
        compiledOut.categoryCounts[categoryIndex] = static_cast<std::uint32_t>(categoryList.size());
        compiledOut.records.insert(compiledOut.records.end(), categoryList.begin(), categoryList.end());
        runningOffset += static_cast<std::uint32_t>(categoryList.size());
    }
    compiledOut.contentSerial = nextContentSerial.fetch_add(1U, std::memory_order_relaxed) + 1U;
}

} // namespace derivean::render::archetypeInstances::detail
