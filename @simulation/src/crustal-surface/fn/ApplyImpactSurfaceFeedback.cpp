// Cohesive impact-to-crustal-surface feedback applier (~540 lines): applies conservative baked crater stratigraphy
// excavation/ejecta transfer, bolide species accretion, conservative impact melt sheet conversion, O'Neill fracture
// damage, and energy-conserving partitioned shock thermal flux with staged per-layer multi-species CSR batching.
#include "crustal-surface/fn/ApplyImpactSurfaceFeedback.hpp"

#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "material/constant/ThermodynamicConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double shockPeakRadiativeTemperatureKelvin = 2600.0;

[[nodiscard]] double computeFourthPower(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
}

// Stages per-cell multi-species CSR modifications across all craters and bolides so every layer inventory is merged at
// most once while preserving bit-exact intermediate readback for overlapping footprints and Airy relief accounting.
struct StagedImpactInventoryOverlay {
    std::uint32_t cellCount = 0U;
    std::array<std::vector<StratigraphyCellSpeciesUpdate>, crustalStratigraphyLayerCount> updatesByLayer{};
    std::array<std::vector<std::uint32_t>, crustalStratigraphyLayerCount> stagedSlotByLayer{};
    std::vector<StratigraphyCellSpeciesUpdate> scratchSingleUpdate;

    [[nodiscard]] const StratigraphyCellSpeciesUpdate* findStagedUpdate(std::uint32_t layerIndex,
                                                                        std::uint32_t cellIndex) const noexcept {
        const auto& slots = stagedSlotByLayer[layerIndex];
        if (slots.empty() || cellIndex >= slots.size()) {
            return nullptr;
        }
        const std::uint32_t stagedSlot = slots[cellIndex];
        if (stagedSlot == invalidStratigraphyInventorySlot) {
            return nullptr;
        }
        return &updatesByLayer[layerIndex][stagedSlot];
    }

    [[nodiscard]] std::uint32_t readLayerSpecies(const CrustalSurfaceState& state, std::uint32_t layerIndex,
                                                 std::uint32_t cellIndex,
                                                 std::span<SpeciesThicknessContribution> entriesOut) const noexcept {
        const StratigraphyCellSpeciesUpdate* staged = findStagedUpdate(layerIndex, cellIndex);
        if (staged == nullptr) {
            return readLayerSpeciesThicknesses(state, layerIndex, cellIndex, entriesOut);
        }
        if (staged->entryCount < 2U) {
            return readLayerSpeciesThicknesses(state, layerIndex, cellIndex, entriesOut,
                                               invalidStratigraphyInventorySlot, true);
        }
        const double totalThickness =
            std::max(static_cast<double>(state.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
        if (!(totalThickness > 0.0) || entriesOut.empty()) {
            return 0U;
        }
        std::uint32_t count = 0U;
        double thicknessSum = 0.0;
        for (std::uint8_t entryIndex = 0U; entryIndex < staged->entryCount && count < entriesOut.size(); ++entryIndex) {
            const auto& entry = staged->entries[entryIndex];
            const double thickness = std::max(static_cast<double>(entry.thicknessMeters), 0.0);
            if (entry.speciesKey != 0U && thickness > 0.0) {
                entriesOut[count++] = SpeciesThicknessContribution{
                    .speciesKey = entry.speciesKey,
                    .thicknessMeters = thickness,
                };
                thicknessSum += thickness;
            }
        }
        if (count > 0U && thicknessSum > 0.0) {
            if (std::abs(thicknessSum - totalThickness) > 1.0e-5 * std::max(totalThickness, 1.0e-12)) {
                const double scaleFactor = totalThickness / thicknessSum;
                for (std::uint32_t index = 0U; index < count; ++index) {
                    entriesOut[index].thicknessMeters *= scaleFactor;
                }
            }
            return count;
        }
        return readLayerSpeciesThicknesses(state, layerIndex, cellIndex, entriesOut, invalidStratigraphyInventorySlot,
                                           true);
    }

    [[nodiscard]] double computeLayerDensity(const CrustalSurfaceState& state, const SpeciesPropertyLookup& lookup,
                                             std::uint32_t layerIndex, std::uint32_t cellIndex) const noexcept {
        const StratigraphyCellSpeciesUpdate* staged = findStagedUpdate(layerIndex, cellIndex);
        if (staged == nullptr) {
            return computeLayerDensityKilogramsPerCubicMeter(state, lookup, layerIndex, cellIndex);
        }
        if (staged->entryCount >= 2U) {
            double weightedDensitySum = 0.0;
            double thicknessSum = 0.0;
            for (std::uint8_t entryIndex = 0U; entryIndex < staged->entryCount; ++entryIndex) {
                const auto& entry = staged->entries[entryIndex];
                const double thickness = std::max(static_cast<double>(entry.thicknessMeters), 0.0);
                if (entry.speciesKey != 0U && thickness > 0.0) {
                    weightedDensitySum += thickness * speciesReferenceDensity(lookup, entry.speciesKey);
                    thicknessSum += thickness;
                }
            }
            if (thicknessSum > 0.0) {
                return weightedDensitySum / thicknessSum;
            }
        }
        return computeLayerDensityKilogramsPerCubicMeterWithSlot(state, lookup, layerIndex, cellIndex,
                                                                 invalidStratigraphyInventorySlot, true);
    }

    [[nodiscard]] double computeAiryElevation(const CrustalSurfaceState& state, const SpeciesPropertyLookup& lookup,
                                              std::uint32_t cellIndex, double mantleDensity) const noexcept {
        const double safeMantleDensity = std::max(mantleDensity, 1.0);
        double elevationMeters = 0.0;
        for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount;
             ++layerIndex) {
            const double thickness =
                std::max(static_cast<double>(state.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
            if (thickness > 0.0) {
                const double density = computeLayerDensity(state, lookup, layerIndex, cellIndex);
                elevationMeters += ((safeMantleDensity - density) / safeMantleDensity) * thickness;
            }
        }
        const auto& pendingCells = state.pendingMobileSurfaceFluid.cells;
        if (!pendingCells.empty()) {
            const auto found =
                std::ranges::lower_bound(pendingCells, cellIndex, {}, &PendingMobileSurfaceFluidCell::cellIndex);
            if (found != pendingCells.end() && found->cellIndex == cellIndex && found->thicknessMeters > 0.0) {
                elevationMeters +=
                    ((safeMantleDensity - found->fluidDensityKilogramsPerCubicMeter) / safeMantleDensity) *
                    found->thicknessMeters;
            }
        }
        return elevationMeters;
    }

    void commitLayerSpecies(CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex,
                            std::span<const SpeciesThicknessContribution> resolvedContributions) {
        auto& slots = stagedSlotByLayer[layerIndex];
        auto& layerUpdates = updatesByLayer[layerIndex];
        if (slots.empty()) {
            slots.assign(cellCount, invalidStratigraphyInventorySlot);
        }
        const std::uint32_t existingStagedSlot = slots[cellIndex];
        if (existingStagedSlot == invalidStratigraphyInventorySlot) {
            const bool originallyInInventory = findLayerMultiSpeciesSlot(state.layerMultiSpeciesInventories[layerIndex],
                                                                         cellIndex) != invalidStratigraphyInventorySlot;
            const std::size_t previousSize = layerUpdates.size();
            commitLayerSpeciesComposition(state, layerIndex, cellIndex, resolvedContributions, layerUpdates,
                                          originallyInInventory);
            if (layerUpdates.size() > previousSize) {
                slots[cellIndex] = static_cast<std::uint32_t>(previousSize);
            }
            return;
        }
        scratchSingleUpdate.clear();
        commitLayerSpeciesComposition(state, layerIndex, cellIndex, resolvedContributions, scratchSingleUpdate, true);
        if (!scratchSingleUpdate.empty()) {
            layerUpdates[existingStagedSlot] = scratchSingleUpdate.front();
        }
    }

    void mixLayerSpecies(CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex,
                         double existingThicknessMeters,
                         std::span<const SpeciesThicknessContribution> incomingContributions) {
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> combined{};
        const std::uint32_t existingCount =
            (existingThicknessMeters > 0.0) ? readLayerSpecies(state, layerIndex, cellIndex, combined) : 0U;
        const std::uint32_t combinedCount = mergeExistingAndIncomingSpeciesContributions(
            combined, existingCount, state.layerPrimarySpeciesKeys[layerIndex][cellIndex], existingThicknessMeters,
            incomingContributions);
        commitLayerSpecies(state, layerIndex, cellIndex,
                           std::span<const SpeciesThicknessContribution>(combined.data(), combinedCount));
    }

    // Removes up to requestedThicknessMeters from [topLayerIndex .. lowerCrustLayerIndex], accumulating removed
    // species scaled by accumulationScale (e.g. cellArea for volume or 1.0 for thickness). Returns total removed [m].
    double excavateTopDownCrustLayers(CrustalSurfaceState& state, std::uint32_t cellIndex, std::uint32_t topLayerIndex,
                                      double requestedThicknessMeters, double accumulationScale,
                                      std::array<double, maximumIndexedSpeciesKey>& accumulatedBySpeciesInOut,
                                      double& accumulatedTotalInOut,
                                      ProvenanceMassParcel* excavatedProvenanceOut = nullptr,
                                      double* excavatedBoundWaterScaledOut = nullptr) {
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> cellEntries{};
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> retainedEntries{};
        double remainingMeters = requestedThicknessMeters;
        double totalRemovedMeters = 0.0;
        for (int layer = static_cast<int>(topLayerIndex);
             layer >= static_cast<int>(lowerCrustLayerIndex) && remainingMeters > 1.0e-6; --layer) {
            const auto layerIndex = static_cast<std::uint32_t>(layer);
            const double layerThickness =
                std::max(static_cast<double>(state.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
            if (!(layerThickness > 0.0)) {
                continue;
            }
            const double removeThickness = std::min(layerThickness, remainingMeters);
            const double keepFraction = std::clamp((layerThickness - removeThickness) / layerThickness, 0.0, 1.0);
            const double takeFraction = 1.0 - keepFraction;
            const std::uint32_t speciesCount = readLayerSpecies(state, layerIndex, cellIndex, cellEntries);

            std::uint32_t retainedCount = 0U;
            for (std::uint32_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                const auto& species = cellEntries[speciesIndex];
                const double takenThickness = species.thicknessMeters * takeFraction;
                const double keptThickness = species.thicknessMeters * keepFraction;
                if (species.speciesKey > 0U && species.speciesKey < maximumIndexedSpeciesKey && takenThickness > 0.0) {
                    const double scaledTaken = takenThickness * accumulationScale;
                    accumulatedBySpeciesInOut[species.speciesKey] += scaledTaken;
                    accumulatedTotalInOut += scaledTaken;
                }
                if (keptThickness > 1.0e-6) {
                    retainedEntries[retainedCount++] = SpeciesThicknessContribution{
                        .speciesKey = species.speciesKey,
                        .thicknessMeters = keptThickness,
                    };
                }
            }
            const double effectiveTakeFraction = (retainedCount == 0U) ? 1.0 : takeFraction;
            commitLayerSpecies(state, layerIndex, cellIndex,
                               std::span<const SpeciesThicknessContribution>(retainedEntries.data(), retainedCount));
            if (excavatedProvenanceOut != nullptr) {
                withdrawProvenanceFractionIntoParcel(state.provenanceState,
                                                     provenanceReservoirIndexForStratigraphyLayer(layerIndex),
                                                     cellIndex, effectiveTakeFraction, *excavatedProvenanceOut);
            }
            if (excavatedBoundWaterScaledOut != nullptr &&
                cellIndex < state.layerBoundWaterMassPerSquareMeter[layerIndex].size()) {
                const double layerWaterPerArea =
                    std::max(static_cast<double>(state.layerBoundWaterMassPerSquareMeter[layerIndex][cellIndex]), 0.0);
                if (layerWaterPerArea > 0.0) {
                    const float keptWaterFloat =
                        static_cast<float>(layerWaterPerArea * std::clamp(1.0 - effectiveTakeFraction, 0.0, 1.0));
                    const double removedWaterPerArea =
                        std::max(0.0, layerWaterPerArea - static_cast<double>(keptWaterFloat));
                    state.layerBoundWaterMassPerSquareMeter[layerIndex][cellIndex] = keptWaterFloat;
                    *excavatedBoundWaterScaledOut += removedWaterPerArea * accumulationScale;
                }
            }
            remainingMeters -= removeThickness;
            totalRemovedMeters += removeThickness;
        }
        return totalRemovedMeters;
    }

    void flushIntoState(CrustalSurfaceState& state) {
        for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount;
             ++layerIndex) {
            if (!updatesByLayer[layerIndex].empty()) {
                applyStratigraphyMultiSpeciesUpdates(state.layerMultiSpeciesInventories[layerIndex],
                                                     updatesByLayer[layerIndex]);
            }
        }
    }
};

} // namespace

void applyImpactSurfaceFeedback(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                const SpeciesPropertyLookup& lookup,
                                std::span<const double> upperMantleDensityKilogramsPerCubicMeter,
                                const crustalImpacts::CrustalImpactSurfaceFeedback& feedback,
                                CrustalSurfaceState& stateInOut) {
    const std::uint32_t cellCount = stateInOut.cellCount;
    if (cellCount == 0U || surfaceGrid.totalCellCount != cellCount) {
        return;
    }
    const double radiusSquared = stateInOut.planetRadiusMeters * stateInOut.planetRadiusMeters;
    const bool trackProvenance = isCrustalProvenanceActive(stateInOut.provenanceState, cellCount);
    const double provenanceEventTimeSeconds = stateInOut.provenanceState.currentElapsedSeconds;
    StagedImpactInventoryOverlay overlay{.cellCount = cellCount};

    // 1. Baked crater stratigraphic overturning (bowl excavation -> rim ejecta deposit, zero double-counted Airy).
    if (!feedback.bakedCraterTransfers.empty()) {
        for (const auto& transfer : feedback.bakedCraterTransfers) {
            if (transfer.cells.empty()) {
                continue;
            }
            std::array<double, maximumIndexedSpeciesKey> excavatedVolumeBySpecies{};
            double totalExcavatedVolumeCubicMeters = 0.0;
            double totalEjectaWeight = 0.0;
            ProvenanceMassParcel excavatedProvenance{};
            double excavatedBoundWaterMassKilograms = 0.0;
            std::vector<double> realizedAiryDeltaMeters(transfer.cells.size(), 0.0);

            // Excavate bowl cells top-down (surfaceCap -> upperCrust -> lowerCrust) conserving every species volume.
            for (std::size_t slot = 0U; slot < transfer.cells.size(); ++slot) {
                const auto& entry = transfer.cells[slot];
                if (entry.cellIndex >= cellCount) {
                    continue;
                }
                totalEjectaWeight += std::max(entry.ejectaDepositWeight, 0.0);
                if (!(entry.excavationThicknessDemandMeters > 0.0)) {
                    continue;
                }
                const double mantleDensity =
                    entry.cellIndex < upperMantleDensityKilogramsPerCubicMeter.size()
                        ? std::max(upperMantleDensityKilogramsPerCubicMeter[entry.cellIndex], 1.0)
                        : lookup.defaultMantleDensityKilogramsPerCubicMeter;
                const double beforeAiryMeters =
                    overlay.computeAiryElevation(stateInOut, lookup, entry.cellIndex, mantleDensity);

                double availableCrustThicknessMeters = 0.0;
                double crustMassPerSquareMeter = 0.0;
                for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount;
                     ++layerIndex) {
                    const double thickness = std::max(
                        static_cast<double>(stateInOut.layerThicknessMeters[layerIndex][entry.cellIndex]), 0.0);
                    availableCrustThicknessMeters += thickness;
                    crustMassPerSquareMeter +=
                        thickness * overlay.computeLayerDensity(stateInOut, lookup, layerIndex, entry.cellIndex);
                }
                if (!(availableCrustThicknessMeters > 1.0e-3)) {
                    continue;
                }
                const double meanCrustDensity = crustMassPerSquareMeter / availableCrustThicknessMeters;
                const double buoyancyRatio = std::clamp((mantleDensity - meanCrustDensity) / mantleDensity, 0.12, 0.40);
                const double requestedExcavationMeters =
                    std::min(availableCrustThicknessMeters, entry.excavationThicknessDemandMeters / buoyancyRatio);
                const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[entry.cellIndex];
                static_cast<void>(overlay.excavateTopDownCrustLayers(
                    stateInOut, entry.cellIndex, surfaceCapLayerIndex, requestedExcavationMeters, cellArea,
                    excavatedVolumeBySpecies, totalExcavatedVolumeCubicMeters,
                    trackProvenance ? &excavatedProvenance : nullptr, &excavatedBoundWaterMassKilograms));

                const double afterAiryMeters =
                    overlay.computeAiryElevation(stateInOut, lookup, entry.cellIndex, mantleDensity);
                realizedAiryDeltaMeters[slot] = afterAiryMeters - beforeAiryMeters;
            }

            // Redeposit exact excavated species volumes onto rim & ejecta cells into surfaceCap (inverted
            // stratigraphy).
            if (totalExcavatedVolumeCubicMeters > 0.0 && totalEjectaWeight > 0.0) {
                std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> depositContributions{};
                for (std::size_t slot = 0U; slot < transfer.cells.size(); ++slot) {
                    const auto& entry = transfer.cells[slot];
                    if (entry.cellIndex >= cellCount || !(entry.ejectaDepositWeight > 0.0)) {
                        continue;
                    }
                    const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[entry.cellIndex];
                    if (!(cellArea > 0.0)) {
                        continue;
                    }
                    const double shareFraction = entry.ejectaDepositWeight / totalEjectaWeight;
                    std::uint32_t depositCount = 0U;
                    for (std::uint32_t key = 1U; key < maximumIndexedSpeciesKey; ++key) {
                        if (!(excavatedVolumeBySpecies[key] > 0.0)) {
                            continue;
                        }
                        const double thicknessMeters = (excavatedVolumeBySpecies[key] * shareFraction) / cellArea;
                        if (thicknessMeters > 0.0) {
                            depositContributions[depositCount++] = SpeciesThicknessContribution{
                                .speciesKey = static_cast<std::uint8_t>(key),
                                .thicknessMeters = thicknessMeters,
                            };
                        }
                    }
                    if (depositCount == 0U) {
                        continue;
                    }
                    const double mantleDensity =
                        entry.cellIndex < upperMantleDensityKilogramsPerCubicMeter.size()
                            ? std::max(upperMantleDensityKilogramsPerCubicMeter[entry.cellIndex], 1.0)
                            : lookup.defaultMantleDensityKilogramsPerCubicMeter;
                    const double beforeAiryMeters =
                        overlay.computeAiryElevation(stateInOut, lookup, entry.cellIndex, mantleDensity);
                    const double existingCap = std::max(
                        static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][entry.cellIndex]),
                        0.0);
                    overlay.mixLayerSpecies(
                        stateInOut, surfaceCapLayerIndex, entry.cellIndex, existingCap,
                        std::span<const SpeciesThicknessContribution>(depositContributions.data(), depositCount));
                    if (trackProvenance && excavatedProvenance.massKilograms > 0.0) {
                        depositProvenanceParcelIntoReservoir(
                            stateInOut.provenanceState, provenanceSurfaceCapReservoirIndex, entry.cellIndex,
                            excavatedProvenance, shareFraction, false, provenanceEventTimeSeconds, true);
                    }
                    if (excavatedBoundWaterMassKilograms > 0.0 &&
                        entry.cellIndex < stateInOut.layerBoundWaterMassPerSquareMeter[surfaceCapLayerIndex].size()) {
                        const double priorCapWater = std::max(
                            static_cast<double>(
                                stateInOut.layerBoundWaterMassPerSquareMeter[surfaceCapLayerIndex][entry.cellIndex]),
                            0.0);
                        stateInOut.layerBoundWaterMassPerSquareMeter[surfaceCapLayerIndex][entry.cellIndex] =
                            static_cast<float>(priorCapWater +
                                               ((excavatedBoundWaterMassKilograms * shareFraction) / cellArea));
                    }
                    const double afterAiryMeters =
                        overlay.computeAiryElevation(stateInOut, lookup, entry.cellIndex, mantleDensity);
                    realizedAiryDeltaMeters[slot] += afterAiryMeters - beforeAiryMeters;
                }
            } else if (trackProvenance && excavatedProvenance.massKilograms > 0.0) {
                creditProvenanceParcelToAblatedExit(stateInOut.provenanceState, excavatedProvenance);
            }

            // Subtract realized Airy delta from cellBakedImpactReliefMeters so Airy + bakedFlexural == targetDelta
            // with zero double counting, preserving zero-mean baked flexural relief over the footprint.
            if (stateInOut.impactCatalog.cellBakedImpactReliefMeters.size() == cellCount) {
                double airyVolumeSum = 0.0;
                double footprintAreaSum = 0.0;
                for (std::size_t slot = 0U; slot < transfer.cells.size(); ++slot) {
                    const std::uint32_t cellIndex = transfer.cells[slot].cellIndex;
                    if (cellIndex >= cellCount) {
                        continue;
                    }
                    const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                    airyVolumeSum += realizedAiryDeltaMeters[slot] * cellArea;
                    footprintAreaSum += cellArea;
                }
                const double meanAiryOffset = footprintAreaSum > 0.0 ? (airyVolumeSum / footprintAreaSum) : 0.0;
                for (std::size_t slot = 0U; slot < transfer.cells.size(); ++slot) {
                    const std::uint32_t cellIndex = transfer.cells[slot].cellIndex;
                    if (cellIndex >= cellCount) {
                        continue;
                    }
                    const double adjustment = realizedAiryDeltaMeters[slot] - meanAiryOffset;
                    stateInOut.impactCatalog.cellBakedImpactReliefMeters[cellIndex] -= static_cast<float>(adjustment);
                }
            }
        }
    }

    // 2. Conservative bolide projectile species accretion into surfaceCap (both solid crust AND molten magma oceans).
    if (!feedback.bolideAccretionDeposits.empty()) {
        for (const auto& deposit : feedback.bolideAccretionDeposits) {
            if (deposit.projectileSpeciesKey == 0U || deposit.projectileSpeciesKey >= maximumIndexedSpeciesKey) {
                continue;
            }
            for (const auto& cellDeposit : deposit.cells) {
                if (cellDeposit.cellIndex >= cellCount || !(cellDeposit.thicknessMeters > 0.0)) {
                    continue;
                }
                const double existingCap = std::max(
                    static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][cellDeposit.cellIndex]),
                    0.0);
                const std::array<SpeciesThicknessContribution, 1U> incoming{{
                    {.speciesKey = deposit.projectileSpeciesKey, .thicknessMeters = cellDeposit.thicknessMeters},
                }};
                overlay.mixLayerSpecies(stateInOut, surfaceCapLayerIndex, cellDeposit.cellIndex, existingCap, incoming);
                if (trackProvenance) {
                    const double cellArea =
                        radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellDeposit.cellIndex];
                    const double accretedMassKilograms = cellDeposit.thicknessMeters * cellArea *
                                                         speciesReferenceDensity(lookup, deposit.projectileSpeciesKey);
                    injectMantleExtractionProvenance(stateInOut.provenanceState, provenanceSurfaceCapReservoirIndex,
                                                     cellDeposit.cellIndex, accretedMassKilograms,
                                                     provenanceEventTimeSeconds, true);
                }
            }
        }
    }

    // 3. Conservative in-place & top-down impact melt sheet conversion into surfaceCap:
    //    every cubic meter of emplaced impact melt comes from actual solid crustal stratigraphy (zero mass
    //    fabrication).
    if (feedback.hasAnyThermalOrMeltChange && feedback.cellImpactMeltThicknessMeters.size() == cellCount) {
        std::array<double, maximumIndexedSpeciesKey> meltedThicknessBySpecies{};
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> meltedContributions{};
        double unrealizedMeltVolumeCubicMeters = 0.0;

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double requestedMeltMeters =
                std::max(static_cast<double>(feedback.cellImpactMeltThicknessMeters[cellIndex]), 0.0);
            if (!(requestedMeltMeters > 0.0)) {
                continue;
            }
            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            const double existingCapMeters =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][cellIndex]), 0.0);
            const double existingUpperMeters =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[upperCrustLayerIndex][cellIndex]), 0.0);
            const double existingLowerMeters =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[lowerCrustLayerIndex][cellIndex]), 0.0);
            const double availableSolidCrustMeters = existingCapMeters + existingUpperMeters + existingLowerMeters;
            if (!(availableSolidCrustMeters > 1.0e-6)) {
                unrealizedMeltVolumeCubicMeters += requestedMeltMeters * cellArea;
                continue;
            }

            const double realizedMeltMeters = std::min(requestedMeltMeters, availableSolidCrustMeters);
            if (requestedMeltMeters > realizedMeltMeters) {
                unrealizedMeltVolumeCubicMeters += (requestedMeltMeters - realizedMeltMeters) * cellArea;
            }
            const double inPlaceCapMeltMeters = std::min(realizedMeltMeters, existingCapMeters);
            if (trackProvenance && inPlaceCapMeltMeters > 0.0 && existingCapMeters > 0.0) {
                resetReservoirCrystallizationTimeFractionInCell(
                    stateInOut.provenanceState, provenanceSurfaceCapReservoirIndex, cellIndex,
                    inPlaceCapMeltMeters / existingCapMeters, provenanceEventTimeSeconds, true);
            }
            const double remainingSubsurfaceMeltMeters = realizedMeltMeters - inPlaceCapMeltMeters;
            if (remainingSubsurfaceMeltMeters > 1.0e-6) {
                meltedThicknessBySpecies.fill(0.0);
                double meltedSubsurfaceTotalMeters = 0.0;
                ProvenanceMassParcel meltedSubsurfaceProvenance{};
                double meltedSubsurfaceWaterPerArea = 0.0;
                static_cast<void>(overlay.excavateTopDownCrustLayers(
                    stateInOut, cellIndex, upperCrustLayerIndex, remainingSubsurfaceMeltMeters, 1.0,
                    meltedThicknessBySpecies, meltedSubsurfaceTotalMeters,
                    trackProvenance ? &meltedSubsurfaceProvenance : nullptr, &meltedSubsurfaceWaterPerArea));

                std::uint32_t meltedSpeciesCount = 0U;
                for (std::uint32_t key = 1U; key < maximumIndexedSpeciesKey; ++key) {
                    if (meltedThicknessBySpecies[key] > 0.0) {
                        meltedContributions[meltedSpeciesCount++] = SpeciesThicknessContribution{
                            .speciesKey = static_cast<std::uint8_t>(key),
                            .thicknessMeters = meltedThicknessBySpecies[key],
                        };
                    }
                }
                if (meltedSpeciesCount > 0U) {
                    overlay.mixLayerSpecies(
                        stateInOut, surfaceCapLayerIndex, cellIndex, existingCapMeters,
                        std::span<const SpeciesThicknessContribution>(meltedContributions.data(), meltedSpeciesCount));
                    if (trackProvenance && meltedSubsurfaceProvenance.massKilograms > 0.0) {
                        depositProvenanceParcelIntoReservoir(
                            stateInOut.provenanceState, provenanceSurfaceCapReservoirIndex, cellIndex,
                            meltedSubsurfaceProvenance, 1.0, true, provenanceEventTimeSeconds, true);
                    }
                    if (meltedSubsurfaceWaterPerArea > 0.0 &&
                        cellIndex < stateInOut.layerBoundWaterMassPerSquareMeter[surfaceCapLayerIndex].size()) {
                        const double priorCapWater =
                            std::max(static_cast<double>(
                                         stateInOut.layerBoundWaterMassPerSquareMeter[surfaceCapLayerIndex][cellIndex]),
                                     0.0);
                        stateInOut.layerBoundWaterMassPerSquareMeter[surfaceCapLayerIndex][cellIndex] =
                            static_cast<float>(priorCapWater + meltedSubsurfaceWaterPerArea);
                    }
                }
            }

            // emplacedSurfaceFluidThicknessMeters tracks cumulative volcanic + impact melt history (including compacted
            // subsurface layers), so add realizedMeltMeters without truncating historical emplaced thickness.
            const double priorEmplaced =
                std::max(static_cast<double>(stateInOut.emplacedSurfaceFluidThicknessMeters[cellIndex]), 0.0);
            stateInOut.emplacedSurfaceFluidThicknessMeters[cellIndex] =
                static_cast<float>(priorEmplaced + realizedMeltMeters);
        }
        if (unrealizedMeltVolumeCubicMeters > 0.0) {
            stateInOut.impactCatalog.cumulativeImpactMeltVolumeCubicMeters = std::max(
                0.0, stateInOut.impactCatalog.cumulativeImpactMeltVolumeCubicMeters - unrealizedMeltVolumeCubicMeters);
        }
    }

    overlay.flushIntoState(stateInOut);

    // 4. O'Neill et al. (2017) cavity-centered & radial through-lithosphere tectonic cracking damage (strictly
    //    separated from optical surface impact breccia).
    if (feedback.hasAnyDamageChange && feedback.cellPlasticDamageBoost.size() == cellCount) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double boost = std::clamp(static_cast<double>(feedback.cellPlasticDamageBoost[cellIndex]), 0.0, 0.98);
            if (!(boost > 0.0)) {
                continue;
            }
            const double prior = std::clamp(static_cast<double>(stateInOut.plasticDamage[cellIndex]), 0.0, 0.98);
            const double combined = 1.0 - (1.0 - prior) * (1.0 - boost);
            stateInOut.plasticDamage[cellIndex] = static_cast<float>(std::clamp(combined, 0.0, 0.98));
        }
    }

    // 5. Energy-conserving residual shock waste-heat delivery (zero silent 2600 K blackbody deletion):
    //    routes super-ceiling shock energy into pending mobile surface fluid enthalpy when present, or preserves full
    //    partitioned residual flux on dry/solid cells.
    if (feedback.hasAnyThermalOrMeltChange && feedback.cellShockHeatFluxWattsPerSquareMeter.size() == cellCount) {
        auto& pendingCells = stateInOut.pendingMobileSurfaceFluid.cells;
        const double stepDurationSeconds = std::max(feedback.stepDurationSeconds, 0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double requestedFlux =
                std::max(static_cast<double>(feedback.cellShockHeatFluxWattsPerSquareMeter[cellIndex]), 0.0);
            if (!(requestedFlux > 0.0)) {
                continue;
            }
            PendingMobileSurfaceFluidCell* pendingCell = nullptr;
            if (!pendingCells.empty() && stepDurationSeconds > 0.0) {
                const auto found =
                    std::ranges::lower_bound(pendingCells, cellIndex, {}, &PendingMobileSurfaceFluidCell::cellIndex);
                if (found != pendingCells.end() && found->cellIndex == cellIndex && found->thicknessMeters > 1.0e-6 &&
                    found->fluidDensityKilogramsPerCubicMeter > 0.0 &&
                    found->specificHeatCapacityJoulesPerKilogramKelvin > 0.0) {
                    pendingCell = &(*found);
                }
            }
            if (pendingCell != nullptr) {
                const double ambientSkin =
                    std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[cellIndex]), 100.0);
                const SurfaceLayerThermalProperties thermalProperties =
                    computeLayerThermalProperties(stateInOut, lookup, surfaceCapLayerIndex, cellIndex);
                const double peakRadiativeTemperatureKelvin = std::max(
                    {shockPeakRadiativeTemperatureKelvin, ambientSkin + 250.0, pendingCell->temperatureKelvin});
                const double radiativeCeiling =
                    thermalProperties.thermalEmissivity *
                    material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                    std::max(0.0, computeFourthPower(peakRadiativeTemperatureKelvin) - computeFourthPower(ambientSkin));
                const double realizedFlux = std::min(requestedFlux, radiativeCeiling);
                const double excessEnergyPerSquareMeter =
                    std::max(0.0, requestedFlux - realizedFlux) * stepDurationSeconds;
                if (excessEnergyPerSquareMeter > 0.0) {
                    const double arealHeatCapacity = pendingCell->thicknessMeters *
                                                     pendingCell->fluidDensityKilogramsPerCubicMeter *
                                                     pendingCell->specificHeatCapacityJoulesPerKilogramKelvin;
                    pendingCell->temperatureKelvin += excessEnergyPerSquareMeter / std::max(arealHeatCapacity, 1.0);
                }
                if (realizedFlux > 0.0) {
                    stateInOut.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex] += static_cast<float>(realizedFlux);
                }
            } else {
                stateInOut.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex] += static_cast<float>(requestedFlux);
            }
        }
    }
}

} // namespace derivean::simulation::crustalSurface
