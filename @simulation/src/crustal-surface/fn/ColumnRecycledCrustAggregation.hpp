#pragma once

#include "crustal-surface/schema/ColumnRecycledCrustMass.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalSurface {

// Distributes a positive surface-cell extensive quantity conservatively onto overlying 3D mantle columns using
// Sinkhorn area-preserving weights when available, falling back to the single parent mantle column otherwise.
template <typename ColumnContributionVisitor>
inline void distributeSurfaceCellQuantityToMantleColumns(const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                                                         std::size_t surfaceCellIndex, double quantity,
                                                         bool hasAreaPreservingWeights, bool hasParentColumnFallback,
                                                         ColumnContributionVisitor&& visitor) {
    if (!(quantity > 0.0)) {
        return;
    }
    if (hasAreaPreservingWeights) {
        const auto& stencilColumns = mapping.barycentricMantleColumns[surfaceCellIndex];
        const auto& stencilWeights = mapping.areaPreservingMantleWeights[surfaceCellIndex];
        double validWeightSum = 0.0;
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            if (stencilColumns[corner] < mapping.mantleColumnCount && stencilWeights[corner] > 0.0) {
                validWeightSum += stencilWeights[corner];
            }
        }
        if (validWeightSum > 0.0) {
            const double inverseValidWeightSum = 1.0 / validWeightSum;
            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                const std::uint32_t mantleColumn = stencilColumns[corner];
                const double weight = stencilWeights[corner];
                if (mantleColumn < mapping.mantleColumnCount && weight > 0.0) {
                    const double columnContribution = quantity * (weight * inverseValidWeightSum);
                    if (columnContribution > 0.0) {
                        visitor(mantleColumn, columnContribution);
                    }
                }
            }
            return;
        }
    }
    if (hasParentColumnFallback) {
        const std::uint32_t parentColumn = mapping.parentMantleColumnBySurfaceCell[surfaceCellIndex];
        if (parentColumn < mapping.mantleColumnCount) {
            visitor(parentColumn, quantity);
        }
    }
}

// Appends conservatively mapped surface-cell recycled mass records onto overlying 3D mantle columns.
inline void appendSinkhornColumnRecycledMass(const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                                             std::uint32_t surfaceCellIndex, std::uint8_t speciesKey,
                                             double massKilograms, bool hasAreaPreservingWeights,
                                             bool hasParentColumnFallback,
                                             std::vector<ColumnRecycledCrustMass>& outputRecords) {
    distributeSurfaceCellQuantityToMantleColumns(mapping, surfaceCellIndex, massKilograms, hasAreaPreservingWeights,
                                                 hasParentColumnFallback,
                                                 [&](std::uint32_t mantleColumn, double columnMass) {
                                                     outputRecords.push_back(ColumnRecycledCrustMass{
                                                         .mantleColumnIndex = mantleColumn,
                                                         .speciesKey = speciesKey,
                                                         .massKilograms = columnMass,
                                                     });
                                                 });
}

// Deterministically merges worker-chunk column recycled crust records in canonical (mantleColumnIndex, speciesKey)
// order using compensated summation so 1T == NT is bitwise identical.
inline void mergeSortedColumnRecycledCrustMasses(std::span<const std::vector<ColumnRecycledCrustMass>> chunkRecordsList,
                                                 std::vector<ColumnRecycledCrustMass>& mergedOut) {
    std::size_t totalRecords = 0U;
    for (const auto& chunkRecords : chunkRecordsList) {
        totalRecords += chunkRecords.size();
    }
    if (totalRecords == 0U) {
        return;
    }
    std::vector<ColumnRecycledCrustMass> merged;
    merged.reserve(totalRecords);
    for (const auto& chunkRecords : chunkRecordsList) {
        merged.insert(merged.end(), chunkRecords.begin(), chunkRecords.end());
    }
    std::ranges::stable_sort(merged,
                             [](const ColumnRecycledCrustMass& left, const ColumnRecycledCrustMass& right) noexcept {
                                 if (left.mantleColumnIndex != right.mantleColumnIndex) {
                                     return left.mantleColumnIndex < right.mantleColumnIndex;
                                 }
                                 return left.speciesKey < right.speciesKey;
                             });
    mergedOut.reserve(mergedOut.size() + merged.size());
    std::size_t cursor = 0U;
    while (cursor < merged.size()) {
        const std::uint32_t columnIndex = merged[cursor].mantleColumnIndex;
        const std::uint8_t speciesKey = merged[cursor].speciesKey;
        world::CompensatedSum groupMassSum{};
        while (cursor < merged.size() && merged[cursor].mantleColumnIndex == columnIndex &&
               merged[cursor].speciesKey == speciesKey) {
            world::accumulate(groupMassSum, merged[cursor].massKilograms);
            ++cursor;
        }
        const double groupMass = world::combined(groupMassSum);
        if (groupMass > 0.0) {
            mergedOut.push_back(ColumnRecycledCrustMass{
                .mantleColumnIndex = columnIndex,
                .speciesKey = speciesKey,
                .massKilograms = groupMass,
            });
        }
    }
}

} // namespace derivean::simulation::crustalSurface
