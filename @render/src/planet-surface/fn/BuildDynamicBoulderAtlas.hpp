#pragma once

#include "planet-surface/schema/DynamicBoulderAtlasData.hpp"
#include "procedural-rock-mesh/fn/BuildProceduralRockBoulderMesh.hpp"
#include "world/fn/OctahedralNormalEncoding.hpp"

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::render::world {

// Builds the static eight-archetype faceted rock boulder atlas centered at the origin with unit equivalent diameter
// and exact cleavage-plane normals (Sutherland & Hodgman 1974; docs/credits.md).
[[nodiscard]] inline DynamicBoulderAtlasData buildDynamicBoulderAtlasData() {
    DynamicBoulderAtlasData atlas{};
    atlas.packedVertexWords.reserve(4096U);
    atlas.triangleIndices.reserve(16384U);

    constexpr std::size_t maximumSixteenBitVertexCount =
        static_cast<std::size_t>(std::numeric_limits<std::uint16_t>::max());

    for (std::uint32_t archetypeIndex = 0U; archetypeIndex < dynamicBoulderArchetypeCount; ++archetypeIndex) {
        const engine::proceduralRockMesh::ProceduralRockMesh boulderMesh =
            engine::proceduralRockMesh::buildProceduralRockBoulderMesh(archetypeIndex);
        if (boulderMesh.vertices.empty() || boulderMesh.triangleIndices.empty() ||
            (boulderMesh.triangleIndices.size() % 3U) != 0U) {
            return DynamicBoulderAtlasData{};
        }

        const std::size_t baseVertexOffset = static_cast<std::size_t>(atlas.totalVertexCount);
        if (baseVertexOffset + boulderMesh.vertices.size() >= maximumSixteenBitVertexCount) {
            return DynamicBoulderAtlasData{};
        }

        const auto firstIndex = static_cast<std::uint32_t>(atlas.triangleIndices.size());
        for (const engine::proceduralRockMesh::ProceduralRockVertex& vertex : boulderMesh.vertices) {
            const float packedNormalWordAsFloat =
                std::bit_cast<float>(packOctahedralNormalSnorm16x2(vertex.unitNormal));
            atlas.packedVertexWords.emplace_back(vertex.positionMeters, packedNormalWordAsFloat);
        }
        for (const std::uint32_t localVertexIndex : boulderMesh.triangleIndices) {
            if (localVertexIndex >= boulderMesh.vertices.size()) {
                return DynamicBoulderAtlasData{};
            }
            atlas.triangleIndices.push_back(static_cast<std::uint16_t>(baseVertexOffset + localVertexIndex));
        }

        const auto indexCount = static_cast<std::uint32_t>(boulderMesh.triangleIndices.size());
        atlas.archetypeRanges[archetypeIndex] = DynamicBoulderArchetypeRange{
            .firstIndex = firstIndex,
            .indexCount = indexCount,
        };
        atlas.totalVertexCount += static_cast<std::uint32_t>(boulderMesh.vertices.size());
        atlas.totalTriangleCount += indexCount / 3U;
        atlas.maximumArchetypeIndexCount = std::max(atlas.maximumArchetypeIndexCount, indexCount);
    }
    // Keep the static 16-bit index buffer 4-byte aligned for compute visibility attribute resolution.
    if ((atlas.triangleIndices.size() & 1U) != 0U) {
        atlas.triangleIndices.push_back(0U);
    }

    return atlas;
}

[[nodiscard]] inline const DynamicBoulderAtlasData& acquireSharedDynamicBoulderAtlas() {
    static const DynamicBoulderAtlasData sharedAtlas = buildDynamicBoulderAtlasData();
    return sharedAtlas;
}

} // namespace derivean::render::world
