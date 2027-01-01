#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::terrain::prismaticMeshlets {

// Matches @terrain/shader/prismatic-meshlets/PrismaticColumnMeshletShared.slang byte-for-byte.
inline constexpr std::uint32_t prismaticColumnMaximumPolygonSides = 8U;
inline constexpr std::uint32_t prismaticColumnPerimeterVertexCount = 16U;
inline constexpr std::uint32_t prismaticColumnCrossFractureBandCount = 3U;
inline constexpr std::uint32_t prismaticColumnRingCount = 12U;
inline constexpr std::uint32_t prismaticColumnJointFloorInnerVertexOffset =
    1U + prismaticColumnRingCount * prismaticColumnPerimeterVertexCount;
inline constexpr std::uint32_t prismaticColumnJointFloorOuterVertexOffset =
    prismaticColumnJointFloorInnerVertexOffset + prismaticColumnMaximumPolygonSides;
inline constexpr std::uint32_t prismaticColumnTotalVertexCount =
    prismaticColumnJointFloorOuterVertexOffset + prismaticColumnMaximumPolygonSides;

inline constexpr std::uint32_t prismaticColumnCapTriangleCount = prismaticColumnPerimeterVertexCount;
inline constexpr std::uint32_t prismaticColumnWallStripCount = prismaticColumnRingCount - 1U;
inline constexpr std::uint32_t prismaticColumnWallTriangleCount =
    prismaticColumnWallStripCount * prismaticColumnPerimeterVertexCount * 2U;
inline constexpr std::uint32_t prismaticColumnJointFloorTriangleCount = prismaticColumnMaximumPolygonSides * 2U;
inline constexpr std::uint32_t prismaticColumnTotalTriangleCount =
    prismaticColumnCapTriangleCount + prismaticColumnWallTriangleCount + prismaticColumnJointFloorTriangleCount;
inline constexpr std::uint32_t prismaticColumnTotalIndexCount = prismaticColumnTotalTriangleCount * 3U;

// Production Band A capacity (8,192 sharp procedural columns, lazily allocated ONLY when columnar outcrops exist).
inline constexpr std::uint32_t productionPrismaticColumnMaximumCapacity = 8192U;
// Catalog turntable capacity (1,024 sharp procedural columns covering the 24x24 m Panská skála cluster).
inline constexpr std::uint32_t catalogPrismaticColumnMaximumCapacity = 1024U;

// 6 x uint32 (24 bytes): first 5 words match SDL_GPUIndexedIndirectDrawCommand; word 5 is monotonic allocation counter.
inline constexpr std::uint32_t prismaticColumnIndirectBufferWordCount = 6U;
inline constexpr std::uint32_t prismaticColumnIndirectBufferBytes =
    prismaticColumnIndirectBufferWordCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));

inline constexpr float productionPrismaticColumnInnerRadiusMeters = 36.0f;
inline constexpr float productionPrismaticColumnOuterFadeStartMeters = 102.0f;
inline constexpr float productionPrismaticColumnOuterFadeEndMeters = 128.0f;

static_assert(prismaticColumnTotalVertexCount == 209U);
static_assert(prismaticColumnTotalTriangleCount == 384U);
static_assert(prismaticColumnTotalIndexCount == 1152U);

} // namespace derivean::terrain::prismaticMeshlets
