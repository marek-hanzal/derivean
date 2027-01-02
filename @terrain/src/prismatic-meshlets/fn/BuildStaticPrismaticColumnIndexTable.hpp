#pragma once

#include "prismatic-meshlets/constant/PrismaticColumnMeshletConstants.hpp"

#include <array>
#include <cstdint>

namespace derivean::terrain::prismaticMeshlets {

// Builds the single shared 1,152-index (2,304-byte) uint16 local index buffer for one watertight chamfered 5-7-sided
// prismatic cooling column: 16 CCW top cap triangles + 11x16x2 CCW beveled wall & V-notch cross-fracture triangles +
// 8x2 CCW watertight recessed dark joint-floor quads. Shared across production @render and @catalog!
[[nodiscard]] consteval std::array<std::uint16_t, prismaticColumnTotalIndexCount>
buildStaticPrismaticColumnIndexTable() noexcept {
    std::array<std::uint16_t, prismaticColumnTotalIndexCount> indices{};
    std::uint32_t cursor = 0U;
    const auto appendTriangle = [&](std::uint32_t first, std::uint32_t second, std::uint32_t third) noexcept {
        indices[cursor++] = static_cast<std::uint16_t>(first);
        indices[cursor++] = static_cast<std::uint16_t>(second);
        indices[cursor++] = static_cast<std::uint16_t>(third);
    };

    const auto ringVertex = [](std::uint32_t ringIndex, std::uint32_t perimeterIndex) noexcept -> std::uint32_t {
        return 1U + ringIndex * prismaticColumnPerimeterVertexCount + perimeterIndex;
    };

    // 1. Top cap triangle fan (16 upward +Y counter-clockwise triangles).
    for (std::uint32_t perimeterIndex = 0U; perimeterIndex < prismaticColumnPerimeterVertexCount; ++perimeterIndex) {
        const std::uint32_t nextPerimeter = (perimeterIndex + 1U) % prismaticColumnPerimeterVertexCount;
        appendTriangle(0U, ringVertex(0U, perimeterIndex), ringVertex(0U, nextPerimeter));
    }

    // 2. 11 wall & cross-fracture strips (Ring 0->1 top rim bevel, Rings 1..10 drums & 3 V-notches, Ring 10->11 base).
    for (std::uint32_t ringIndex = 0U; ringIndex < prismaticColumnWallStripCount; ++ringIndex) {
        for (std::uint32_t perimeterIndex = 0U; perimeterIndex < prismaticColumnPerimeterVertexCount;
             ++perimeterIndex) {
            const std::uint32_t nextPerimeter = (perimeterIndex + 1U) % prismaticColumnPerimeterVertexCount;
            const std::uint32_t topStart = ringVertex(ringIndex, perimeterIndex);
            const std::uint32_t topEnd = ringVertex(ringIndex, nextPerimeter);
            const std::uint32_t bottomStart = ringVertex(ringIndex + 1U, perimeterIndex);
            const std::uint32_t bottomEnd = ringVertex(ringIndex + 1U, nextPerimeter);
            appendTriangle(topStart, bottomStart, topEnd);
            appendTriangle(topEnd, bottomStart, bottomEnd);
        }
    }

    // 3. Watertight recessed dark joint floor quads (8 upward +Y counter-clockwise quads sealing 2-4 cm gaps).
    for (std::uint32_t cornerIndex = 0U; cornerIndex < prismaticColumnMaximumPolygonSides; ++cornerIndex) {
        const std::uint32_t nextCorner = (cornerIndex + 1U) % prismaticColumnMaximumPolygonSides;
        const std::uint32_t innerStart = prismaticColumnJointFloorInnerVertexOffset + cornerIndex;
        const std::uint32_t innerEnd = prismaticColumnJointFloorInnerVertexOffset + nextCorner;
        const std::uint32_t outerStart = prismaticColumnJointFloorOuterVertexOffset + cornerIndex;
        const std::uint32_t outerEnd = prismaticColumnJointFloorOuterVertexOffset + nextCorner;
        appendTriangle(innerStart, outerStart, innerEnd);
        appendTriangle(innerEnd, outerStart, outerEnd);
    }

    return indices;
}

// Compile-time precomputed 2,304-byte .rodata index buffer (0 ms startup, 0 stack/heap allocation).
inline constexpr std::array<std::uint16_t, prismaticColumnTotalIndexCount> staticPrismaticColumnIndexTable =
    buildStaticPrismaticColumnIndexTable();

static_assert([]() consteval {
    for (const std::uint16_t vertexIndex : staticPrismaticColumnIndexTable) {
        if (vertexIndex >= prismaticColumnTotalVertexCount) {
            return false;
        }
    }
    return staticPrismaticColumnIndexTable.size() == prismaticColumnTotalIndexCount;
}());

} // namespace derivean::terrain::prismaticMeshlets
