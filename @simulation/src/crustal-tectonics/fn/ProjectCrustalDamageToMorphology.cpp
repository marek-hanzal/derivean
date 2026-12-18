#include "crustal-tectonics/fn/ProjectCrustalDamageToMorphology.hpp"

#include "crustal-tectonics/constant/CrustalTectonicsConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::crustalTectonics {

void projectCrustalSurfaceDamageToMorphologyMemory(const world::MaterialFields& fields,
                                                   const crustalSurface::CrustalSurfaceState& crustalSurface,
                                                   PlanetaryMorphologyMemory& morphologyMemoryInOut,
                                                   core::WorkQueue* workQueue) {
    if (!fields.grid || crustalSurface.cellCount == 0U ||
        crustalSurface.plasticDamage.size() != crustalSurface.cellCount) {
        return;
    }
    const auto& mantleGrid = *fields.grid;
    const std::uint32_t mantleColumnCount = mantleGrid.totalCellCount;
    if (morphologyMemoryInOut.columns.size() != mantleColumnCount ||
        crustalSurface.mantleSubdivisionLevel != mantleGrid.subdivisionLevel) {
        return;
    }

    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(crustalSurface.subdivisionLevel);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(crustalSurface.mantleSubdivisionLevel,
                                                                               crustalSurface.subdivisionLevel);
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    if (surfaceGrid.totalCellCount != crustalSurface.cellCount || mapping->mantleColumnCount != mantleColumnCount) {
        return;
    }

    const bool useSinkhornWeights =
        mapping->barycentricSupportOffsetsByMantleColumn.size() == static_cast<std::size_t>(mantleColumnCount) + 1U &&
        mapping->areaPreservingSupportWeightsByMantleColumn.size() ==
            mapping->barycentricSupportCellsByMantleColumn.size();
    const std::span<const std::uint32_t> columnSupportOffsets =
        useSinkhornWeights ? std::span<const std::uint32_t>{mapping->barycentricSupportOffsetsByMantleColumn}
                           : std::span<const std::uint32_t>{mapping->surfaceChildrenOffsetsByMantleColumn};
    const std::span<const std::uint32_t> columnSupportCells =
        useSinkhornWeights ? std::span<const std::uint32_t>{mapping->barycentricSupportCellsByMantleColumn}
                           : std::span<const std::uint32_t>{mapping->surfaceChildrenByMantleColumn};
    const std::span<const double> columnSupportWeights =
        useSinkhornWeights ? std::span<const double>{mapping->areaPreservingSupportWeightsByMantleColumn}
                           : std::span<const double>{};

    constexpr std::uint32_t projectionBatchSize = 256U;
    const std::size_t batchCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(mantleColumnCount) + projectionBatchSize - 1U) / projectionBatchSize);

    const auto projectColumnBatch = [&](std::size_t batchIndex) noexcept {
        const std::uint32_t firstColumn = static_cast<std::uint32_t>(batchIndex * projectionBatchSize);
        const std::uint32_t lastColumn = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(firstColumn) + projectionBatchSize, mantleColumnCount));
        for (std::uint32_t columnIndex = firstColumn; columnIndex < lastColumn; ++columnIndex) {
            const std::uint32_t firstSlot = columnSupportOffsets[columnIndex];
            const std::uint32_t lastSlot = columnSupportOffsets[columnIndex + 1U];
            world::CompensatedSum areaWeightedDamage{};
            world::CompensatedSum areaWeightTotal{};
            for (std::uint32_t slot = firstSlot; slot < lastSlot; ++slot) {
                const std::uint32_t surfaceCell = columnSupportCells[slot];
                const double weight = useSinkhornWeights ? columnSupportWeights[slot] : 1.0;
                const double effectiveSolidAngle = weight * surfaceGrid.cellSolidAnglesSteradians[surfaceCell];
                if (!(effectiveSolidAngle > 0.0)) {
                    continue;
                }
                // Percolation-localized damage-to-strain equivalence (Bercovici & Ricard 2014, matching
                // EvaluateThinShellRheology.cpp): quiet early interiors (D ~ 0.05-0.10) yield negligible equivalent
                // plastic strain (0.0004-0.0015 << 0.05), while mature L_surface rifts/arcs (D ~ 0.70-0.98) yield
                // 0.074-0.144 for full L_mantle volcanic conduit opening.
                constexpr double localizedDamageToEquivalentStrainScale = 0.15;
                const double clampedDamage =
                    std::clamp(static_cast<double>(crustalSurface.plasticDamage[surfaceCell]), 0.0, 1.0);
                const double localizedDamage = clampedDamage * clampedDamage;
                const double equivalentPlasticStrain = localizedDamageToEquivalentStrainScale * localizedDamage;
                world::accumulate(areaWeightedDamage, effectiveSolidAngle * equivalentPlasticStrain);
                world::accumulate(areaWeightTotal, effectiveSolidAngle);
            }
            const double totalWeight = world::combined(areaWeightTotal);
            const double projectedPlasticStrain =
                totalWeight > 0.0 ? (world::combined(areaWeightedDamage) / totalWeight) : 0.0;
            morphologyMemoryInOut.columns[columnIndex].accumulatedPlasticStrain =
                std::clamp(projectedPlasticStrain, 0.0, defaultMaximumAccumulatedPlasticStrain);
        }
    };

    if (workQueue != nullptr && batchCount >= 2U) {
        workQueue->runBatch(batchCount, projectColumnBatch);
    } else {
        for (std::size_t batchIndex = 0U; batchIndex < batchCount; ++batchIndex) {
            projectColumnBatch(batchIndex);
        }
    }
}

} // namespace derivean::simulation::crustalTectonics
