#pragma once

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/DirtyClipmapBufferSpan.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::sparseSdf::detail {

// Maximum disjoint dirty spans retained verbatim per clipmap ring before collapsing into one bounding range.
// Row scrolls emit 1..4 spans and remain small exact copies, while toroidal column scrolls emit 128 single-cell spans
// that otherwise trigger 256+ driver blit allocations per scrolled ring.
inline constexpr std::uint32_t maximumDirectDirtyClipmapSpansPerRing = 4U;

inline void coalesceDirtyClipmapSpansPerRing(std::vector<terrain::sparseSdf::DirtyClipmapBufferSpan>& dirtySpansInOut) {
    if (dirtySpansInOut.size() <= 1U) {
        return;
    }

    constexpr std::uint32_t cellsPerRing = terrain::sparseSdf::sparseSdfClipmapCellsPerRing;
    constexpr std::uint32_t ringCount = terrain::sparseSdf::sparseSdfClipmapRingCount;

    struct RingDirtySpanSummary {
        std::array<terrain::sparseSdf::DirtyClipmapBufferSpan, maximumDirectDirtyClipmapSpansPerRing> directSpans{};
        std::uint32_t spanCount = 0U;
        std::uint32_t minimumCellIndex = 0xFFFFFFFFU;
        std::uint32_t maximumCellEnd = 0U;
        bool hasFullRingSpan = false;
    };

    std::array<RingDirtySpanSummary, ringCount> ringSummaries{};
    std::array<terrain::sparseSdf::DirtyClipmapBufferSpan, 16U> crossRingSpans{};
    std::uint32_t crossRingSpanCount = 0U;

    for (const terrain::sparseSdf::DirtyClipmapBufferSpan& span : dirtySpansInOut) {
        if (span.cellCount == 0U) {
            continue;
        }
        const std::uint32_t spanEnd = span.firstCellIndex + span.cellCount;
        const std::uint32_t firstRingIndex = span.firstCellIndex / cellsPerRing;
        const std::uint32_t lastRingIndex = (spanEnd - 1U) / cellsPerRing;
        if (firstRingIndex == lastRingIndex && firstRingIndex < ringCount) {
            RingDirtySpanSummary& summary = ringSummaries[firstRingIndex];
            summary.minimumCellIndex = std::min(summary.minimumCellIndex, span.firstCellIndex);
            summary.maximumCellEnd = std::max(summary.maximumCellEnd, spanEnd);
            if (span.cellCount >= cellsPerRing) {
                summary.hasFullRingSpan = true;
            }
            if (summary.spanCount < maximumDirectDirtyClipmapSpansPerRing) {
                summary.directSpans[summary.spanCount] = span;
            }
            ++summary.spanCount;
        } else if (crossRingSpanCount < crossRingSpans.size()) {
            crossRingSpans[crossRingSpanCount++] = span;
        } else {
            return;
        }
    }

    dirtySpansInOut.clear();
    for (std::uint32_t ringIndex = 0U; ringIndex < ringCount; ++ringIndex) {
        RingDirtySpanSummary& summary = ringSummaries[ringIndex];
        if (summary.spanCount == 0U) {
            continue;
        }
        if (summary.hasFullRingSpan) {
            dirtySpansInOut.push_back(terrain::sparseSdf::DirtyClipmapBufferSpan{
                .firstCellIndex = ringIndex * cellsPerRing,
                .cellCount = cellsPerRing,
            });
            continue;
        }
        if (summary.spanCount > maximumDirectDirtyClipmapSpansPerRing) {
            dirtySpansInOut.push_back(terrain::sparseSdf::DirtyClipmapBufferSpan{
                .firstCellIndex = summary.minimumCellIndex,
                .cellCount = summary.maximumCellEnd - summary.minimumCellIndex,
            });
            continue;
        }

        auto spansEnd = summary.directSpans.begin() + static_cast<std::ptrdiff_t>(summary.spanCount);
        std::sort(summary.directSpans.begin(), spansEnd,
                  [](const terrain::sparseSdf::DirtyClipmapBufferSpan& left,
                     const terrain::sparseSdf::DirtyClipmapBufferSpan& right) noexcept {
                      return left.firstCellIndex < right.firstCellIndex;
                  });
        terrain::sparseSdf::DirtyClipmapBufferSpan merged = summary.directSpans[0U];
        for (std::uint32_t index = 1U; index < summary.spanCount; ++index) {
            const terrain::sparseSdf::DirtyClipmapBufferSpan& next = summary.directSpans[index];
            const std::uint32_t mergedEnd = merged.firstCellIndex + merged.cellCount;
            const std::uint32_t nextEnd = next.firstCellIndex + next.cellCount;
            if (next.firstCellIndex <= mergedEnd) {
                merged.cellCount = std::max(mergedEnd, nextEnd) - merged.firstCellIndex;
            } else {
                dirtySpansInOut.push_back(merged);
                merged = next;
            }
        }
        dirtySpansInOut.push_back(merged);
    }

    for (std::uint32_t index = 0U; index < crossRingSpanCount; ++index) {
        dirtySpansInOut.push_back(crossRingSpans[index]);
    }
}

inline void markMesoDirtyBitmaskRange(
    std::array<std::uint32_t, terrain::meso_evolution::liveMesoClipmapDirtyBitmaskWordCount>& bitmaskInOut,
    std::uint32_t firstCellIndex, std::uint32_t endCellIndex) noexcept {
    if (firstCellIndex >= endCellIndex) {
        return;
    }
    const std::uint32_t firstWordIndex = firstCellIndex >> 5U;
    const std::uint32_t lastWordIndex = (endCellIndex - 1U) >> 5U;
    const std::uint32_t firstBitOffset = firstCellIndex & 31U;
    const std::uint32_t lastBitCount = ((endCellIndex - 1U) & 31U) + 1U;
    const std::uint32_t firstWordMask = ~0U << firstBitOffset;
    const std::uint32_t lastWordMask = (lastBitCount == 32U) ? ~0U : ((1U << lastBitCount) - 1U);
    if (firstWordIndex == lastWordIndex) {
        bitmaskInOut[firstWordIndex] |= (firstWordMask & lastWordMask);
        return;
    }
    bitmaskInOut[firstWordIndex] |= firstWordMask;
    for (std::uint32_t wordIndex = firstWordIndex + 1U; wordIndex < lastWordIndex; ++wordIndex) {
        bitmaskInOut[wordIndex] = 0xFFFFFFFFU;
    }
    bitmaskInOut[lastWordIndex] |= lastWordMask;
}

} // namespace derivean::render::sparseSdf::detail
