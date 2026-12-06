#pragma once

#include "geometry/type/CubedSphere.hpp"
#include "geomorphology/type/CascadeTile.hpp"
#include "geomorphology/type/RollingHistory.hpp"

#include <cstdint>
#include <filesystem>
#include <optional>
#include <span>
#include <vector>

namespace derivean::geomorphology {

inline constexpr uint32_t CascadeTileMagic = 0x54565244u;    // 'DRVT'
inline constexpr uint32_t CascadeHistoryMagic = 0x48565244u; // 'DRVH'
inline constexpr uint32_t CascadeCacheSchemaVersion = 2u;

// Deterministic compressed binary codec for physical-field CascadeTiles (magic 'DRVT',
// schema/physics/geometry versioning, IEEE CRC-32 header + payload checksums, LZ block compression).
std::vector<uint8_t> encodeCascadeTile(const CascadeTile& tile);
std::optional<CascadeTile> decodeCascadeTile(std::span<const uint8_t> bytes,
                                             uint32_t expectedPhysicsVersion = 0u);

// Deterministic 64-bit content hash over the canonical encoded byte representation of `tile`.
uint64_t hashCascadeTile(const CascadeTile& tile);

// Atomic disk persistence (`*.tmp -> flush -> fsync -> rename`) and validated read.
bool writeCascadeTileFile(const std::filesystem::path& path, const CascadeTile& tile);
std::optional<CascadeTile> readCascadeTileFile(const std::filesystem::path& path,
                                               uint32_t expectedPhysicsVersion = 0u);

// Deterministic cache file path partitioned by world seed, snapshot revision, physics version, and key.
std::filesystem::path cascadeTileCachePath(const std::filesystem::path& root,
                                           uint64_t seed,
                                           uint64_t snapshotRevision,
                                           uint32_t physicsModelVersion,
                                           geometry::TileKey key);

// OS-appropriate per-user app-cache root for precomputed compressed cascade tiles.
std::filesystem::path defaultCascadeCacheRoot();

// Deterministic compressed binary codec for `RollingHistoryWindow` (magic 'DRVH', ready for P1-3).
std::vector<uint8_t> encodeRollingHistory(const RollingHistoryWindow& window);
std::optional<RollingHistoryWindow> decodeRollingHistory(std::span<const uint8_t> bytes);

} // namespace derivean::geomorphology
