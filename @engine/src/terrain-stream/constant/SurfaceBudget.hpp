#pragma once
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainStream {
// Bound one worker sweep to 16,384 distinct tiles. The byte caps below apply
// independently, including to a page that changes width as a neighbour enters.
inline constexpr std::size_t maximumSurfaceTiles = 16384;
inline constexpr std::size_t maximumSurfaceBytes = 96 * 1024 * 1024;
inline constexpr std::size_t maximumSurfaceFaceBytes = 48 * 1024 * 1024;
inline constexpr std::size_t maximumSurfaceFaces = maximumSurfaceFaceBytes / sizeof(std::uint32_t);
// Two disjoint sets leave 120 MiB of the 256 MiB device budget for the local
// windows, exterior and attachments. The renderer checks the complete live set.
inline constexpr std::size_t maximumSurfacePageBytes = 68 * 1024 * 1024;
} // namespace derivean::engine::terrainStream
