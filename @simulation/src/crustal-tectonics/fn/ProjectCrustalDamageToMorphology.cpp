// Cohesive 2D-to-3D crustal morphology projection utilities (~260 lines): projects 2D thin-shell plastic damage,
// upper/lower crustal thickness, and mechanical lithosphere overburden onto coarse 3D mantle column grids.
#include "crustal-tectonics/fn/ProjectCrustalDamageToMorphology.hpp"

#include "crustal-tectonics/constant/CrustalTectonicsConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalTectonics {
namespace {

template <typename SampleSurfaceCell, typename CommitMantleColumn>
void projectSurfaceFieldToMantleColumnsSinkhorn(const world::MaterialFields& fields,
                                                const crustalSurface::CrustalSurfaceState& crustalSurface,
                                                core::WorkQueue* workQueue, SampleSurfaceCell&& sampleSurfaceCell,
                                                CommitMantleColumn&& commitMantleColumn) {
    if (!fields.grid || crustalSurface.cellCount == 0U) {
        return;
    }
    const auto& mantleGrid = *fields.grid;
    const std::uint32_t mantleColumnCount = mantleGrid.totalCellCount;
    if (crustalSurface.mantleSubdivisionLevel != mantleGrid.subdivisionLevel) {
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
        const auto firstColumn = static_cast<std::uint32_t>(batchIndex * projectionBatchSize);
        const auto lastColumn = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(firstColumn) + projectionBatchSize, mantleColumnCount));
        for (std::uint32_t columnIndex = firstColumn; columnIndex < lastColumn; ++columnIndex) {
            const std::uint32_t firstSlot = columnSupportOffsets[columnIndex];
            const std::uint32_t lastSlot = columnSupportOffsets[columnIndex + 1U];
            world::CompensatedSum areaWeightedSum{};
            world::CompensatedSum areaWeightTotal{};
            for (std::uint32_t slot = firstSlot; slot < lastSlot; ++slot) {
                const std::uint32_t surfaceCell = columnSupportCells[slot];
                const double weight = useSinkhornWeights ? columnSupportWeights[slot] : 1.0;
                const double effectiveSolidAngle = weight * surfaceGrid.cellSolidAnglesSteradians[surfaceCell];
                if (!(effectiveSolidAngle > 0.0)) {
                    continue;
                }
                world::accumulate(areaWeightedSum, effectiveSolidAngle * sampleSurfaceCell(surfaceCell));
                world::accumulate(areaWeightTotal, effectiveSolidAngle);
            }
            const double totalWeight = world::combined(areaWeightTotal);
            const double projectedValue = totalWeight > 0.0 ? (world::combined(areaWeightedSum) / totalWeight) : 0.0;
            commitMantleColumn(columnIndex, projectedValue);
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

} // namespace

void projectCrustalSurfaceDamageToMorphologyMemory(const world::MaterialFields& fields,
                                                   const crustalSurface::CrustalSurfaceState& crustalSurface,
                                                   PlanetaryMorphologyMemory& morphologyMemoryInOut,
                                                   core::WorkQueue* workQueue) {
    if (!fields.grid || crustalSurface.cellCount == 0U ||
        crustalSurface.plasticDamage.size() != crustalSurface.cellCount ||
        morphologyMemoryInOut.columns.size() != fields.grid->totalCellCount) {
        return;
    }

    // Percolation-localized damage-to-strain equivalence (Bercovici & Ricard 2014, matching
    // EvaluateThinShellRheology.cpp): quiet early interiors (D ~ 0.05-0.10) yield negligible equivalent plastic strain
    // (0.0004-0.0015 << 0.05), while mature L_surface rifts/arcs (D ~ 0.70-0.98) yield 0.074-0.144 for full L_mantle
    // volcanic conduit opening.
    constexpr double localizedDamageToEquivalentStrainScale = 0.15;
    projectSurfaceFieldToMantleColumnsSinkhorn(
        fields, crustalSurface, workQueue,
        [&](std::uint32_t surfaceCell) noexcept {
            const double clampedDamage =
                std::clamp(static_cast<double>(crustalSurface.plasticDamage[surfaceCell]), 0.0, 1.0);
            return localizedDamageToEquivalentStrainScale * clampedDamage * clampedDamage;
        },
        [&](std::uint32_t columnIndex, double projectedPlasticStrain) noexcept {
            morphologyMemoryInOut.columns[columnIndex].accumulatedPlasticStrain =
                std::clamp(projectedPlasticStrain, 0.0, defaultMaximumAccumulatedPlasticStrain);
        });
}

std::vector<crustalSurface::CrustalColumnThicknessBreakdown> projectAuthoritativeCrustThicknessBreakdownToMantleColumns(
    const world::MaterialFields& fields, const crustalSurface::CrustalSurfaceState& crustalSurface,
    core::WorkQueue* workQueue, const crustalSurface::SpeciesPropertyLookup* lookup) {
    std::vector<crustalSurface::CrustalColumnThicknessBreakdown> columnBreakdowns;
    const std::uint32_t surfaceCellCount = crustalSurface.cellCount;
    if (!fields.grid || surfaceCellCount == 0U ||
        crustalSurface.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].size() != surfaceCellCount ||
        crustalSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex].size() != surfaceCellCount ||
        crustalSurface.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex].size() != surfaceCellCount) {
        return columnBreakdowns;
    }

    std::vector<double> pendingFluidThicknessBySurfaceCell;
    std::vector<double> pendingFluidMassPerSquareMeterBySurfaceCell;
    if (!crustalSurface.pendingMobileSurfaceFluid.cells.empty()) {
        pendingFluidThicknessBySurfaceCell.assign(surfaceCellCount, 0.0);
        pendingFluidMassPerSquareMeterBySurfaceCell.assign(surfaceCellCount, 0.0);
        for (const auto& pendingCell : crustalSurface.pendingMobileSurfaceFluid.cells) {
            if (pendingCell.cellIndex < surfaceCellCount && pendingCell.thicknessMeters > 0.0) {
                pendingFluidThicknessBySurfaceCell[pendingCell.cellIndex] += pendingCell.thicknessMeters;
                pendingFluidMassPerSquareMeterBySurfaceCell[pendingCell.cellIndex] +=
                    pendingCell.thicknessMeters * std::max(pendingCell.fluidDensityKilogramsPerCubicMeter, 0.0);
            }
        }
    }

    columnBreakdowns.assign(fields.grid->totalCellCount, crustalSurface::CrustalColumnThicknessBreakdown{});
    projectSurfaceFieldToMantleColumnsSinkhorn(
        fields, crustalSurface, workQueue,
        [&](std::uint32_t surfaceCell) noexcept {
            const double pendingThickness =
                pendingFluidThicknessBySurfaceCell.empty() ? 0.0 : pendingFluidThicknessBySurfaceCell[surfaceCell];
            return crustalSurface::computeCellCrustalColumnThicknessBreakdown(crustalSurface, surfaceCell,
                                                                              pendingThickness)
                .lowerCrustThicknessMeters;
        },
        [&](std::uint32_t columnIndex, double projectedLowerMeters) noexcept {
            columnBreakdowns[columnIndex].lowerCrustThicknessMeters = std::max(projectedLowerMeters, 0.0);
        });
    projectSurfaceFieldToMantleColumnsSinkhorn(
        fields, crustalSurface, workQueue,
        [&](std::uint32_t surfaceCell) noexcept {
            const double pendingThickness =
                pendingFluidThicknessBySurfaceCell.empty() ? 0.0 : pendingFluidThicknessBySurfaceCell[surfaceCell];
            return crustalSurface::computeCellCrustalColumnThicknessBreakdown(crustalSurface, surfaceCell,
                                                                              pendingThickness)
                .upperAndSurfaceThicknessMeters;
        },
        [&](std::uint32_t columnIndex, double projectedUpperAndSurfaceMeters) noexcept {
            columnBreakdowns[columnIndex].upperAndSurfaceThicknessMeters =
                std::max(projectedUpperAndSurfaceMeters, 0.0);
        });
    if (lookup != nullptr) {
        projectSurfaceFieldToMantleColumnsSinkhorn(
            fields, crustalSurface, workQueue,
            [&](std::uint32_t surfaceCell) noexcept {
                double columnMassPerSquareMeter = pendingFluidMassPerSquareMeterBySurfaceCell.empty()
                                                      ? 0.0
                                                      : pendingFluidMassPerSquareMeterBySurfaceCell[surfaceCell];
                for (std::uint32_t layerIndex = crustalSurface::lowerCrustLayerIndex;
                     layerIndex < crustalSurface::crustalStratigraphyLayerCount; ++layerIndex) {
                    const double thickness = std::max(
                        static_cast<double>(crustalSurface.layerThicknessMeters[layerIndex][surfaceCell]), 0.0);
                    if (thickness > 0.0) {
                        columnMassPerSquareMeter +=
                            thickness * crustalSurface::computeLayerDensityKilogramsPerCubicMeter(
                                            crustalSurface, *lookup, layerIndex, surfaceCell);
                    }
                }
                return columnMassPerSquareMeter;
            },
            [&](std::uint32_t columnIndex, double projectedMassPerSquareMeter) noexcept {
                const double totalThickness = columnBreakdowns[columnIndex].totalThicknessMeters();
                if (totalThickness > 0.0 && projectedMassPerSquareMeter > 0.0) {
                    columnBreakdowns[columnIndex].meanCrustDensityKilogramsPerCubicMeter =
                        projectedMassPerSquareMeter / totalThickness;
                }
            });
    }
    return columnBreakdowns;
}

std::vector<double> projectAuthoritativeCrustThicknessToMantleColumns(
    const world::MaterialFields& fields, const crustalSurface::CrustalSurfaceState& crustalSurface,
    core::WorkQueue* workQueue) {
    const auto breakdowns =
        projectAuthoritativeCrustThicknessBreakdownToMantleColumns(fields, crustalSurface, workQueue);
    std::vector<double> columnCrustThicknessMeters;
    columnCrustThicknessMeters.reserve(breakdowns.size());
    for (const auto& breakdown : breakdowns) {
        columnCrustThicknessMeters.push_back(breakdown.totalThicknessMeters());
    }
    return columnCrustThicknessMeters;
}

std::vector<double> projectAuthoritativeLithosphereThicknessToMantleColumns(
    const world::MaterialFields& fields, const crustalSurface::CrustalSurfaceState& crustalSurface,
    core::WorkQueue* workQueue) {
    std::vector<double> columnLithosphereThicknessMeters;
    const std::uint32_t surfaceCellCount = crustalSurface.cellCount;
    if (!fields.grid || surfaceCellCount == 0U ||
        crustalSurface.thermalLithosphereThicknessMeters.size() != surfaceCellCount) {
        return columnLithosphereThicknessMeters;
    }
    const bool hasDepletedKeel = crustalSurface.depletedMantleKeelThicknessMeters.size() == surfaceCellCount;
    const bool hasCrustLayers =
        crustalSurface.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].size() == surfaceCellCount &&
        crustalSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex].size() == surfaceCellCount &&
        crustalSurface.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex].size() == surfaceCellCount;

    columnLithosphereThicknessMeters.assign(fields.grid->totalCellCount, 0.0);
    projectSurfaceFieldToMantleColumnsSinkhorn(
        fields, crustalSurface, workQueue,
        [&](std::uint32_t surfaceCell) noexcept {
            const double thermalMeters =
                std::max(static_cast<double>(crustalSurface.thermalLithosphereThicknessMeters[surfaceCell]), 0.0);
            const double keelMeters =
                hasDepletedKeel
                    ? std::max(static_cast<double>(crustalSurface.depletedMantleKeelThicknessMeters[surfaceCell]), 0.0)
                    : 0.0;
            const double crustMeters =
                hasCrustLayers
                    ? crustalSurface::computeCellCrustalColumnThicknessBreakdown(crustalSurface, surfaceCell, 0.0)
                          .totalThicknessMeters()
                    : 0.0;
            return std::max(thermalMeters + keelMeters, crustMeters);
        },
        [&](std::uint32_t columnIndex, double projectedLithosphereMeters) noexcept {
            columnLithosphereThicknessMeters[columnIndex] = std::max(projectedLithosphereMeters, 0.0);
        });
    return columnLithosphereThicknessMeters;
}

} // namespace derivean::simulation::crustalTectonics
