#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::render::simulation {

// Complete resident memory accounting across every container owned by SurfaceRegionPersistenceState,
// measuring allocated vector capacity bytes and hash-table node/bucket bytes so unshrunk buffers and
// live tick ledgers are never hidden from memory bounds (#137).
struct ResidentReplayMemoryAccounting {
    std::size_t committedEventLedgerBytes = 0U;
    std::uint64_t committedEventLogicalCount = 0ULL;
    std::size_t committedEventRunCount = 0U;
    std::size_t shiftHistoryBytes = 0U;
    std::size_t modificationHistoryBytes = 0U;
    std::size_t visitedRegionHistoryRecordBytes = 0U;
    std::size_t planetCellSnapshotBytes = 0U;
    std::size_t persistentModifiedSiteMetadataBytes = 0U;
    std::size_t persistentModifiedSiteHotSnapshotBytes = 0U;
    std::size_t surfaceRegionCacheMetadataBytes = 0U;
    std::size_t surfaceRegionCacheSnapshotBytes = 0U;
    std::size_t rollbackAndBackupBytes = 0U;
    std::size_t totalReplayMetadataBytes = 0U;
    std::size_t totalResidentReplayBytes = 0U;
};

} // namespace derivean::render::simulation
