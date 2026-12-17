#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

inline constexpr std::array<std::uint8_t, 8U> persistentSurfaceFlowCodecMagicBytes{'D', 'R', 'V', 'S',
                                                                                   'F', 'L', 'O', 'W'};
inline constexpr std::uint32_t persistentSurfaceFlowCodecFormatVersion = 4U;
// Single unified read/write byte budget shared by encoder, decoder, and .sflow disk persistence.
inline constexpr std::size_t persistentSurfaceFlowMaximumArchiveBytes = 128U * 1024U * 1024U;
inline constexpr std::size_t persistentSurfaceFlowMaximumEncodedTileRecords = 4096U;
inline constexpr std::size_t persistentSurfaceFlowMaximumEncodedSeamRecords = 16384U;
inline constexpr std::size_t persistentSurfaceFlowMaximumEncodedVectorElements = 65536U;

// Encodes all evolved active hot tiles, cold-archived tiles, inter-tile seam discharges, bounded seam flux
// histories, cumulative ledgers, skin temperatures, and cryptographic planet-state binding into a self-contained
// little-endian binary64 payload with trailing SHA-256 integrity digest. Enforces maximumArchiveBytes by
// deterministically pruning the oldest cold archived tiles when needed; fails explicitly if active hot tiles
// alone exceed the budget.
[[nodiscard]] std::expected<std::vector<std::byte>, std::string> encodePersistentSurfaceFlowStore(
    const PersistentSurfaceFlowStore& store, const planetRun::Snapshot& planetSnapshot,
    std::size_t maximumArchiveBytes = persistentSurfaceFlowMaximumArchiveBytes);

// Decodes a binary PersistentSurfaceFlowStore payload against the matching committed planetSnapshot,
// validating byte budget, magic, version, trailing SHA-256 integrity digest, planet seed, grid subdivision level,
// matter revision, and full committed planet-state SHA-256 fingerprint (even when allowRunIdentityRebind is true
// for cross-restart disk loads) and restoring every hot tile, cold tile, seam discharge, seam flux history,
// skin temperature, and cumulative ledger bit-for-bit identically.
[[nodiscard]] std::expected<PersistentSurfaceFlowStore, std::string> decodePersistentSurfaceFlowStore(
    std::span<const std::byte> encodedBytes, const planetRun::Snapshot& planetSnapshot,
    core::WorkQueue* workQueue = nullptr, bool allowRunIdentityRebind = false,
    std::size_t maximumArchiveBytes = persistentSurfaceFlowMaximumArchiveBytes);

} // namespace derivean::engine::surfaceFlowPatch
