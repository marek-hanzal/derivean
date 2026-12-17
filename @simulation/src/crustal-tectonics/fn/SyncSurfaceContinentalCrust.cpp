#include "crustal-tectonics/fn/SyncSurfaceContinentalCrust.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalTectonics {

std::expected<bool, std::string> synchronizeSurfaceShellContinentalCrust(
    world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    const crustalSurface::CrustalSurfaceState& crustalSurface, core::WorkQueue* workQueue) {
    if (!fields.grid || fields.radialLayerCount == 0U || crustalSurface.cellCount == 0U) {
        return false;
    }
    const auto& mantleGrid = *fields.grid;
    const std::uint32_t mantleLevel = mantleGrid.subdivisionLevel;
    const std::uint32_t surfaceLevel = crustalSurface.subdivisionLevel;
    if (crustalSurface.mantleSubdivisionLevel != mantleLevel) {
        return false;
    }
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceLevel);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(mantleLevel, surfaceLevel);
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        return false;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    if (surfaceGrid.totalCellCount != crustalSurface.cellCount) {
        return false;
    }

    const crustalSurface::SpeciesPropertyLookup lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const double mantleDensity = lookup.defaultMantleDensityKilogramsPerCubicMeter;
    const std::uint8_t basementKey = lookup.defaultMantleSpeciesKey;
    if (basementKey == 0U || basementKey >= crustalSurface::maximumIndexedSpeciesKey ||
        lookup.equations[basementKey] == nullptr) {
        return false;
    }
    const std::uint32_t silicateFamily = lookup.equations[basementKey]->conservedChemicalFamily;

    // Resolve primary buoyant continental endmember and mafic intermediate species purely from EOS metadata.
    std::uint32_t buoyantComponentKey = 0U;
    std::uint32_t maficReservoirKey = 0U;
    for (const auto& law : laws) {
        const auto& equation = law.equationOfState;
        if (equation.conservedChemicalFamily != silicateFamily ||
            equation.volatileCondensationTemperatureKelvin > 0.0) {
            continue;
        }
        if (law.component < crustalSurface::maximumIndexedSpeciesKey &&
            crustalSurface::isSpeciesBuoyantEndmember(lookup, static_cast<std::uint8_t>(law.component),
                                                      mantleDensity)) {
            if (buoyantComponentKey == 0U) {
                buoyantComponentKey = law.component;
            }
        } else if (law.component != basementKey && equation.referenceDensityKilogramsPerCubicMeter < mantleDensity &&
                   equation.partialMeltProductComponent != 0U) {
            if (maficReservoirKey == 0U) {
                maficReservoirKey = law.component;
            }
        }
    }
    if (buoyantComponentKey == 0U) {
        return false;
    }

    // Aggregate authoritative buoyant continental crust mass per L_mantle column from L_surface stratigraphy.
    const std::uint32_t mantleColumnCount = mantleGrid.totalCellCount;
    const double surfaceRadiusMeters = std::max(crustalSurface.planetRadiusMeters, 1.0);
    const double radiusSquared = surfaceRadiusMeters * surfaceRadiusMeters;
    std::vector<double> targetBuoyantMassByColumn(mantleColumnCount, 0.0);

    const auto& upperInventory = crustalSurface.layerMultiSpeciesInventories[crustalSurface::upperCrustLayerIndex];
    const auto& lowerInventory = crustalSurface.layerMultiSpeciesInventories[crustalSurface::lowerCrustLayerIndex];
    const auto& capInventory = crustalSurface.layerMultiSpeciesInventories[crustalSurface::surfaceCapLayerIndex];
    std::vector<std::uint32_t> upperSlots;
    std::vector<std::uint32_t> lowerSlots;
    std::vector<std::uint32_t> capSlots;
    crustalSurface::populateLayerMultiSpeciesSlotLookup(upperInventory, crustalSurface.cellCount, upperSlots,
                                                        workQueue);
    crustalSurface::populateLayerMultiSpeciesSlotLookup(lowerInventory, crustalSurface.cellCount, lowerSlots,
                                                        workQueue);
    crustalSurface::populateLayerMultiSpeciesSlotLookup(capInventory, crustalSurface.cellCount, capSlots, workQueue);

    const bool hasAreaPreservingSupport =
        mapping->barycentricSupportOffsetsByMantleColumn.size() == static_cast<std::size_t>(mantleColumnCount) + 1U &&
        mapping->areaPreservingSupportWeightsByMantleColumn.size() ==
            mapping->barycentricSupportCellsByMantleColumn.size();

    constexpr std::uint32_t columnChunkSize = 256U;
    const std::size_t chunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(mantleColumnCount) + columnChunkSize - 1U) / columnChunkSize);
    const auto aggregateChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * columnChunkSize);
        const std::uint32_t endColumn = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginColumn) + columnChunkSize, mantleColumnCount));
        std::array<crustalSurface::SpeciesThicknessContribution, crustalSurface::maximumIndexedSpeciesKey> entries{};
        for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::uint32_t supportBegin = hasAreaPreservingSupport
                                                   ? mapping->barycentricSupportOffsetsByMantleColumn[columnIndex]
                                                   : mapping->surfaceChildrenOffsetsByMantleColumn[columnIndex];
            const std::uint32_t supportEnd = hasAreaPreservingSupport
                                                 ? mapping->barycentricSupportOffsetsByMantleColumn[columnIndex + 1U]
                                                 : mapping->surfaceChildrenOffsetsByMantleColumn[columnIndex + 1U];
            world::CompensatedSum columnMassSum{};
            for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
                const std::uint32_t surfaceCell = hasAreaPreservingSupport
                                                      ? mapping->barycentricSupportCellsByMantleColumn[supportSlot]
                                                      : mapping->surfaceChildrenByMantleColumn[supportSlot];
                const double supportWeight =
                    hasAreaPreservingSupport ? mapping->areaPreservingSupportWeightsByMantleColumn[supportSlot] : 1.0;
                const double weightedCellArea =
                    supportWeight * radiusSquared * surfaceGrid.cellSolidAnglesSteradians[surfaceCell];
                if (!(weightedCellArea > 0.0)) {
                    continue;
                }
                const std::array<std::uint32_t, 3> slots{
                    lowerSlots.empty() ? crustalSurface::invalidStratigraphyInventorySlot : lowerSlots[surfaceCell],
                    upperSlots.empty() ? crustalSurface::invalidStratigraphyInventorySlot : upperSlots[surfaceCell],
                    capSlots.empty() ? crustalSurface::invalidStratigraphyInventorySlot : capSlots[surfaceCell],
                };
                for (std::uint32_t layerOffset = 0U; layerOffset < 3U; ++layerOffset) {
                    const std::uint32_t layerIndex = crustalSurface::lowerCrustLayerIndex + layerOffset;
                    if (!(crustalSurface.layerThicknessMeters[layerIndex][surfaceCell] > 0.0F)) {
                        continue;
                    }
                    const std::uint32_t count = crustalSurface::readLayerSpeciesThicknesses(
                        crustalSurface, layerIndex, surfaceCell, entries, slots[layerOffset], true);
                    for (std::uint32_t entryIndex = 0U; entryIndex < count; ++entryIndex) {
                        const std::uint8_t key = entries[entryIndex].speciesKey;
                        if (entries[entryIndex].thicknessMeters > 0.0 &&
                            crustalSurface::isSpeciesBuoyantEndmember(lookup, key, mantleDensity)) {
                            const double speciesDensity = crustalSurface::speciesReferenceDensity(lookup, key);
                            world::accumulate(columnMassSum,
                                              entries[entryIndex].thicknessMeters * weightedCellArea * speciesDensity);
                        }
                    }
                }
            }
            targetBuoyantMassByColumn[columnIndex] = world::combined(columnMassSum);
        }
    };
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, aggregateChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            aggregateChunk(chunkIndex);
        }
    }

    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    bool needsAnyUpdate = false;
    for (std::uint32_t columnIndex = 0U; columnIndex < mantleColumnCount; ++columnIndex) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
        double currentBuoyant = 0.0;
        for (const auto& entry : world::componentsAt(fields, surfaceCell)) {
            if (entry.component == buoyantComponentKey) {
                currentBuoyant += entry.kilograms;
            }
        }
        const double target = targetBuoyantMassByColumn[columnIndex];
        if (std::abs(target - currentBuoyant) > 1.0e-6 * std::max({target, currentBuoyant, 1.0e12})) {
            needsAnyUpdate = true;
            break;
        }
    }
    if (!needsAnyUpdate) {
        return false;
    }

    std::vector<std::uint32_t> extraKeys{buoyantComponentKey, static_cast<std::uint32_t>(basementKey)};
    if (maficReservoirKey != 0U) {
        extraKeys.push_back(maficReservoirKey);
    }
    matter::DenseSpeciesTable table = matter::unpackDenseSpeciesTable(fields, extraKeys);
    const std::size_t speciesCount = table.componentKeys.size();
    const std::size_t buoyantIndex = matter::findSpeciesColumnIndex(table, buoyantComponentKey);
    const std::size_t basementIndex = matter::findSpeciesColumnIndex(table, static_cast<std::uint32_t>(basementKey));
    const std::size_t maficIndex =
        maficReservoirKey != 0U ? matter::findSpeciesColumnIndex(table, maficReservoirKey) : speciesCount;
    if (buoyantIndex >= speciesCount || basementIndex >= speciesCount) {
        return false;
    }

    bool anyChanged = false;
    for (std::uint32_t columnIndex = 0U; columnIndex < mantleColumnCount; ++columnIndex) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
        const std::size_t offset = static_cast<std::size_t>(surfaceCell) * speciesCount;
        double& buoyantMass = table.cellSpeciesMassesKilograms[offset + buoyantIndex];
        double& basementMass = table.cellSpeciesMassesKilograms[offset + basementIndex];
        const double maficMass =
            maficIndex < speciesCount ? table.cellSpeciesMassesKilograms[offset + maficIndex] : 0.0;
        const double totalAdjustableSilicate = buoyantMass + basementMass + maficMass;
        if (!(totalAdjustableSilicate > 0.0)) {
            continue;
        }
        // Keep at least 15% non-buoyant basement silicate inside the coarse ~100 km surface shell so sub-crustal
        // lithospheric mantle continuity is preserved even beneath thick 45-60 km collisional orogens. Snap
        // numerical-dust targets cleanly to zero so A -> B -> A roundtrips are strictly path-independent.
        double clampedTarget = std::clamp(targetBuoyantMassByColumn[columnIndex], 0.0, 0.85 * totalAdjustableSilicate);
        if (clampedTarget <= 1.0e-12 * totalAdjustableSilicate) {
            clampedTarget = 0.0;
        }
        const double delta = clampedTarget - buoyantMass;
        if (std::abs(delta) <= 1.0e-15 * totalAdjustableSilicate) {
            continue;
        }
        // Exchange felsic mass strictly against the mantle basement species (forsterite) first so drifting continents
        // A -> B -> A never irreversibly convert mafic basalt into mantle peridotite; draw from mafic only if the
        // basement reservoir is genuinely exhausted. Assign buoyantMass directly to clampedTarget whenever the full
        // exchange succeeds so subtracting b - (b - t) for tiny boundary targets never amplifies IEEE-754 cancellation.
        if (delta > 0.0) {
            double remaining = delta;
            const double fromBasement = std::min(remaining, basementMass);
            basementMass -= fromBasement;
            remaining -= fromBasement;
            if (remaining > 0.0 && maficIndex < speciesCount && maficMass > 0.0) {
                const double fromMafic = std::min(remaining, table.cellSpeciesMassesKilograms[offset + maficIndex]);
                table.cellSpeciesMassesKilograms[offset + maficIndex] -= fromMafic;
                remaining -= fromMafic;
            }
            if (remaining == 0.0) {
                buoyantMass = clampedTarget;
            } else {
                buoyantMass += (delta - remaining);
            }
        } else {
            const double returnMass = buoyantMass - clampedTarget;
            buoyantMass = clampedTarget;
            basementMass += returnMass;
        }
        anyChanged = true;
    }

    if (anyChanged) {
        if (auto repacked = matter::repackDenseSpeciesTable(table, fields, "Continental crust synchronization");
            !repacked) {
            return std::unexpected(std::move(repacked.error()));
        }
    }
    return anyChanged;
}

} // namespace derivean::simulation::crustalTectonics
