#pragma once

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/fn/BuildArchetypeInstanceBaseMeshes.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyArchetypeInstanceMeshLibraryContracts() {
    using namespace render::archetypeInstances;
    const ArchetypeInstanceMeshLibrary& library = acquireSharedArchetypeInstanceMeshLibrary();
    if (!library.valid()) {
        std::fprintf(stderr, "[archetype-instances] base mesh library is invalid\n");
        return false;
    }
    for (std::uint16_t categoryCode = 1U; categoryCode <= 6U; ++categoryCode) {
        const ArchetypeInstanceMeshRange& range =
            library.categoryRanges[resolveArchetypeInstanceCategoryIndex(categoryCode)];
        if (range.vertexCount < 30U || range.vertexCount > 60U || range.indexCount < 18U ||
            (range.indexCount % 3U) != 0U) {
            std::fprintf(stderr, "[archetype-instances] category %u unexpected mesh counts verts=%u indices=%u\n",
                         categoryCode, range.vertexCount, range.indexCount);
            return false;
        }
        float minimumY = std::numeric_limits<float>::infinity();
        float maximumY = -std::numeric_limits<float>::infinity();
        for (std::uint32_t localVertex = 0U; localVertex < range.vertexCount; ++localVertex) {
            const std::size_t wordBase = static_cast<std::size_t>(range.firstVertex + localVertex) * 2U;
            const glm::vec4 positionWord = library.packedVertexWords[wordBase];
            const glm::vec4 normalWord = library.packedVertexWords[wordBase + 1U];
            const float normalLength = glm::length(glm::vec3(normalWord));
            if (!std::isfinite(positionWord.x) || !std::isfinite(positionWord.y) || !std::isfinite(positionWord.z) ||
                std::abs(normalLength - 1.0f) > 1.0e-3f || positionWord.w < -1.0e-4f || positionWord.w > 1.0001f ||
                normalWord.w <= 0.0f || normalWord.w > 1.0001f) {
                std::fprintf(stderr, "[archetype-instances] category %u invalid vertex %u\n", categoryCode,
                             localVertex);
                return false;
            }
            minimumY = std::min(minimumY, positionWord.y);
            maximumY = std::max(maximumY, positionWord.y);
        }
        const float expectedBase = isArchetypeInstanceDoubleSidedCategory(categoryCode)
                                       ? -0.06f
                                       : ((categoryCode == 2U || categoryCode == 5U) ? -0.22f : -0.18f);
        if (std::abs(minimumY - expectedBase) > 0.02f || !(maximumY > 0.25f)) {
            std::fprintf(stderr, "[archetype-instances] category %u base=%.3f (expected %.3f) top=%.3f\n", categoryCode,
                         minimumY, expectedBase, maximumY);
            return false;
        }
        if (!isArchetypeInstanceDoubleSidedCategory(categoryCode)) {
            const glm::vec3 center{0.0f, 0.5f * (minimumY + maximumY), 0.0f};
            for (std::uint32_t offset = 0U; offset < range.indexCount; offset += 3U) {
                const glm::vec3 pointZero(
                    library.packedVertexWords[library.triangleIndices[range.firstIndex + offset] * 2U]);
                const glm::vec3 pointOne(
                    library.packedVertexWords[library.triangleIndices[range.firstIndex + offset + 1U] * 2U]);
                const glm::vec3 pointTwo(
                    library.packedVertexWords[library.triangleIndices[range.firstIndex + offset + 2U] * 2U]);
                const glm::vec3 crossVector = glm::cross(pointOne - pointZero, pointTwo - pointZero);
                if (glm::dot(crossVector, (pointZero + pointOne + pointTwo) * (1.0f / 3.0f) - center) <= 0.0f) {
                    std::fprintf(stderr, "[archetype-instances] category %u inverted triangle at %u\n", categoryCode,
                                 offset);
                    return false;
                }
            }
        }
    }
    std::printf("[archetype-instances] mesh library verified: 6 categories, %u total vertices, %u total triangles\n",
                library.totalVertexCount, library.totalTriangleCount);
    return true;
}

} // namespace derivean::application::test
