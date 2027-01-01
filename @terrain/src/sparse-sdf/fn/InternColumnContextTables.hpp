#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::terrain::sparseSdf::detail {

template <typename PackedGpuRecord>
[[nodiscard]] inline std::uint64_t hashPackedGpuRecordBytes(const PackedGpuRecord& record) noexcept {
    static_assert(sizeof(PackedGpuRecord) % sizeof(std::uint64_t) == 0U);
    constexpr std::size_t wordCount = sizeof(PackedGpuRecord) / sizeof(std::uint64_t);
    std::array<std::uint64_t, wordCount> words{};
    std::memcpy(words.data(), &record, sizeof(PackedGpuRecord));
    // 64-bit FNV-1a (Fowler, Noll, & Vo 1994; docs/credits.md) mixed per 64-bit word.
    std::uint64_t hash = 14695981039346656037ULL;
    for (const std::uint64_t word : words) {
        hash ^= word;
        hash *= 1099511628211ULL;
        hash ^= (hash >> 33U);
    }
    return hash != 0U ? hash : 1ULL;
}

template <typename PackedGpuRecord>
[[nodiscard]] inline bool arePackedGpuRecordBytesEqual(const PackedGpuRecord& firstRecord,
                                                       const PackedGpuRecord& secondRecord) noexcept {
    static_assert(sizeof(PackedGpuRecord) % sizeof(std::uint64_t) == 0U);
    constexpr std::size_t wordCount = sizeof(PackedGpuRecord) / sizeof(std::uint64_t);
    std::array<std::uint64_t, wordCount> firstWords{};
    std::array<std::uint64_t, wordCount> secondWords{};
    std::memcpy(firstWords.data(), &firstRecord, sizeof(PackedGpuRecord));
    std::memcpy(secondWords.data(), &secondRecord, sizeof(PackedGpuRecord));
    return firstWords == secondWords;
}

template <typename PackedGpuRecord>
inline void seedDefaultInternHashSlot(
    std::array<OpenAddressedInternSlot, sparseSdfInternHashTableCapacity>& internTable,
    const PackedGpuRecord& defaultRecord) noexcept {
    const std::uint64_t defaultHash = hashPackedGpuRecordBytes(defaultRecord);
    const std::uint32_t probeSlot = static_cast<std::uint32_t>(defaultHash) & sparseSdfInternHashTableMask;
    internTable[probeSlot] = OpenAddressedInternSlot{.hash = defaultHash, .entryIndex = 0U};
}

inline void recordInternTableOverflowDiagnostic(ColumnContextClipmapState& clipmapState, const char* tableName,
                                                std::uint32_t epochEndLimit) noexcept {
    ++clipmapState.internTableOverflowCount;
    if (!clipmapState.loggedInternTableOverflow) {
        clipmapState.loggedInternTableOverflow = true;
        std::fprintf(
            stderr,
            "[sparse-sdf] WARNING: %s intern table saturated at epoch limit %u; falling back to default slot 0 "
            "(overflowCount=%llu)\n",
            tableName, epochEndLimit, static_cast<unsigned long long>(clipmapState.internTableOverflowCount));
    }
}

template <typename PackedGpuRecord>
[[nodiscard]] inline std::uint32_t internPackedGpuRecord(
    ColumnContextClipmapState& clipmapState, std::vector<PackedGpuRecord>& gpuRecords,
    std::array<OpenAddressedInternSlot, sparseSdfInternHashTableCapacity>& internTable,
    std::uint32_t& epochWriteCursorInOut, std::uint32_t epochEndLimit, const PackedGpuRecord& candidateRecord,
    std::uint64_t candidateHash, const char* tableName, bool& tablesChangedOut) {
    std::uint32_t probeSlot = static_cast<std::uint32_t>(candidateHash) & sparseSdfInternHashTableMask;
    for (std::uint32_t probeCount = 0U; probeCount < sparseSdfInternHashTableCapacity; ++probeCount) {
        OpenAddressedInternSlot& slot = internTable[probeSlot];
        if (slot.entryIndex == sparseSdfInternInvalidSlotIndex) {
            if (epochWriteCursorInOut >= epochEndLimit) {
                recordInternTableOverflowDiagnostic(clipmapState, tableName, epochEndLimit);
                return 0U;
            }
            const std::uint32_t newIndex = epochWriteCursorInOut++;
            if (newIndex < gpuRecords.size()) {
                gpuRecords[newIndex] = candidateRecord;
            } else {
                gpuRecords.push_back(candidateRecord);
            }
            slot = OpenAddressedInternSlot{.hash = candidateHash, .entryIndex = newIndex};
            tablesChangedOut = true;
            return newIndex;
        }
        if (slot.hash == candidateHash && arePackedGpuRecordBytesEqual(gpuRecords[slot.entryIndex], candidateRecord)) {
            return slot.entryIndex;
        }
        probeSlot = (probeSlot + 1U) & sparseSdfInternHashTableMask;
    }
    recordInternTableOverflowDiagnostic(clipmapState, tableName, epochEndLimit);
    return 0U;
}

void flipInternTablesForPreservedReanchorEpoch(ColumnContextClipmapState& clipmapState);

void ensureCachedVoronoiColumnStratigraphy(
    ColumnContextClipmapState& clipmapState, const engine::surfaceExplorer::SurfaceRelief& relief,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState, bool hasValidPlanetary);

void ensureFallbackVoronoiColumnStratigraphy(
    ColumnContextClipmapState& clipmapState, std::size_t columnIndex,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState);

} // namespace derivean::terrain::sparseSdf::detail
