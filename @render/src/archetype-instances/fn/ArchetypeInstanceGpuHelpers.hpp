#pragma once

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/schema/ArchetypeInstanceDrawBucket.hpp"
#include "archetype-instances/schema/ArchetypeInstanceGpuRecord.hpp"
#include "archetype-instances/schema/ArchetypeInstanceMeshRange.hpp"
#include "archetype-instances/schema/CompiledTileArchetypeInstances.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::render::archetypeInstances::detail {

[[nodiscard]] inline std::uint32_t planCategoryInstanceBuckets(
    std::span<const CompiledTileArchetypeInstances* const> cameraVisibleTiles,
    std::span<const CompiledTileArchetypeInstances* const> shadowOnlyTiles,
    std::array<ArchetypeInstanceDrawBucket, archetypeInstanceCategoryCount>& bucketsOut) noexcept {
    std::array<std::uint32_t, archetypeInstanceCategoryCount> cameraCounts{};
    std::array<std::uint32_t, archetypeInstanceCategoryCount> shadowOnlyCounts{};
    for (const CompiledTileArchetypeInstances* tileInstances : cameraVisibleTiles) {
        if (tileInstances == nullptr || tileInstances->empty()) {
            continue;
        }
        for (std::size_t categoryIndex = 0U; categoryIndex < archetypeInstanceCategoryCount; ++categoryIndex) {
            cameraCounts[categoryIndex] += tileInstances->categoryCounts[categoryIndex];
        }
    }
    for (const CompiledTileArchetypeInstances* tileInstances : shadowOnlyTiles) {
        if (tileInstances == nullptr || tileInstances->empty()) {
            continue;
        }
        for (std::size_t categoryIndex = 0U; categoryIndex < archetypeInstanceCategoryCount; ++categoryIndex) {
            const std::uint16_t categoryCode =
                resolveArchetypeInstanceCategoryCode(static_cast<std::uint32_t>(categoryIndex));
            if (isArchetypeInstanceShadowCasterCategory(categoryCode)) {
                shadowOnlyCounts[categoryIndex] += tileInstances->categoryCounts[categoryIndex];
            }
        }
    }

    std::uint32_t totalRecordCount = 0U;
    for (std::size_t categoryIndex = 0U; categoryIndex < archetypeInstanceCategoryCount; ++categoryIndex) {
        const std::uint32_t remainingCapacity = archetypeInstanceMaximumRecordCapacity > totalRecordCount
                                                    ? (archetypeInstanceMaximumRecordCapacity - totalRecordCount)
                                                    : 0U;
        const std::uint32_t cappedCamera = std::min(cameraCounts[categoryIndex], remainingCapacity);
        const std::uint32_t cappedShadowOnly =
            std::min(shadowOnlyCounts[categoryIndex], remainingCapacity - cappedCamera);
        bucketsOut[categoryIndex] = ArchetypeInstanceDrawBucket{
            .firstInstance = totalRecordCount,
            .cameraInstanceCount = cappedCamera,
            .shadowOnlyInstanceCount = cappedShadowOnly,
            .categoryCode = resolveArchetypeInstanceCategoryCode(static_cast<std::uint32_t>(categoryIndex)),
        };
        totalRecordCount += cappedCamera + cappedShadowOnly;
    }
    return totalRecordCount;
}

inline void copyBucketedTileInstancesToStaging(
    std::span<const CompiledTileArchetypeInstances* const> cameraVisibleTiles,
    std::span<const CompiledTileArchetypeInstances* const> shadowOnlyTiles,
    const std::array<ArchetypeInstanceDrawBucket, archetypeInstanceCategoryCount>& buckets,
    ArchetypeInstanceGpuRecord* destinationRecords) noexcept {
    for (std::size_t categoryIndex = 0U; categoryIndex < archetypeInstanceCategoryCount; ++categoryIndex) {
        const ArchetypeInstanceDrawBucket& bucket = buckets[categoryIndex];
        std::uint32_t cameraWritten = 0U;
        for (const CompiledTileArchetypeInstances* tileInstances : cameraVisibleTiles) {
            if (tileInstances == nullptr || cameraWritten >= bucket.cameraInstanceCount) {
                continue;
            }
            const std::uint32_t tileCount = tileInstances->categoryCounts[categoryIndex];
            if (tileCount == 0U) {
                continue;
            }
            const std::uint32_t copyCount = std::min(tileCount, bucket.cameraInstanceCount - cameraWritten);
            std::memcpy(destinationRecords + bucket.firstInstance + cameraWritten,
                        tileInstances->records.data() + tileInstances->categoryOffsets[categoryIndex],
                        static_cast<std::size_t>(copyCount) * sizeof(ArchetypeInstanceGpuRecord));
            cameraWritten += copyCount;
        }
        std::uint32_t shadowWritten = 0U;
        for (const CompiledTileArchetypeInstances* tileInstances : shadowOnlyTiles) {
            if (tileInstances == nullptr || shadowWritten >= bucket.shadowOnlyInstanceCount) {
                continue;
            }
            const std::uint32_t tileCount = tileInstances->categoryCounts[categoryIndex];
            if (tileCount == 0U) {
                continue;
            }
            const std::uint32_t copyCount = std::min(tileCount, bucket.shadowOnlyInstanceCount - shadowWritten);
            std::memcpy(destinationRecords + bucket.firstInstance + bucket.cameraInstanceCount + shadowWritten,
                        tileInstances->records.data() + tileInstances->categoryOffsets[categoryIndex],
                        static_cast<std::size_t>(copyCount) * sizeof(ArchetypeInstanceGpuRecord));
            shadowWritten += copyCount;
        }
    }
}

[[nodiscard]] inline bool isShadowCascadeBeyondInstanceRange(const glm::mat4& lightViewProjection) noexcept {
    const glm::vec3 rowZero{lightViewProjection[0][0], lightViewProjection[1][0], lightViewProjection[2][0]};
    const float rowZeroLength = glm::length(rowZero);
    return rowZeroLength > 1.0e-7f &&
           (1.0f / rowZeroLength) > archetypeInstanceMaximumShadowCascadeBoundingRadiusMeters;
}

inline void summarizeActiveInstanceDrawCounts(
    const std::array<ArchetypeInstanceDrawBucket, archetypeInstanceCategoryCount>& buckets,
    const std::array<ArchetypeInstanceMeshRange, archetypeInstanceCategoryCount>& meshRanges,
    std::size_t& cameraTotalOut, std::size_t& cameraSolidOut, std::size_t& shadowCastingOut,
    std::size_t& activeDrawCallsOut, std::size_t& activeTrianglesOut) noexcept {
    cameraTotalOut = cameraSolidOut = shadowCastingOut = activeDrawCallsOut = activeTrianglesOut = 0U;
    for (std::size_t categoryIndex = 0U; categoryIndex < archetypeInstanceCategoryCount; ++categoryIndex) {
        const ArchetypeInstanceDrawBucket& bucket = buckets[categoryIndex];
        const ArchetypeInstanceMeshRange& meshRange = meshRanges[categoryIndex];
        cameraTotalOut += bucket.cameraInstanceCount;
        if (isArchetypeInstanceShadowCasterCategory(bucket.categoryCode)) {
            cameraSolidOut += bucket.cameraInstanceCount;
            shadowCastingOut += bucket.totalShadowInstanceCount();
        }
        if (bucket.cameraInstanceCount > 0U && meshRange.indexCount >= 3U) {
            ++activeDrawCallsOut;
            activeTrianglesOut += static_cast<std::size_t>(bucket.cameraInstanceCount) *
                                  (static_cast<std::size_t>(meshRange.indexCount) / 3U);
        }
    }
}

} // namespace derivean::render::archetypeInstances::detail
