// Cohesive impact-to-crustal-surface feedback applier (437 lines): applies conservative baked crater stratigraphy
// excavation/ejecta transfer, bolide species accretion, O'Neill fracture damage, and impact melt/shock thermal flux
// with staged per-layer multi-species CSR batching (single sorted merge per modified layer).
#include "crustal-surface/fn/ApplyImpactSurfaceFeedback.hpp"

#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;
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
    StagedImpactInventoryOverlay overlay{.cellCount = cellCount};

    // 1. Baked crater stratigraphic overturning (bowl excavation -> rim ejecta deposit, zero double-counted Airy).
    if (!feedback.bakedCraterTransfers.empty()) {
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> cellEntries{};
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> retainedEntries{};

        for (const auto& transfer : feedback.bakedCraterTransfers) {
            if (transfer.cells.empty()) {
                continue;
            }
            std::array<double, maximumIndexedSpeciesKey> excavatedVolumeBySpecies{};
            double totalExcavatedVolumeCubicMeters = 0.0;
            double totalEjectaWeight = 0.0;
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
                double remainingExcavationMeters =
                    std::min(availableCrustThicknessMeters, entry.excavationThicknessDemandMeters / buoyancyRatio);
                const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[entry.cellIndex];

                for (int layer = static_cast<int>(crustalStratigraphyLayerCount) - 1;
                     layer >= static_cast<int>(lowerCrustLayerIndex) && remainingExcavationMeters > 1.0e-6; --layer) {
                    const auto layerIndex = static_cast<std::uint32_t>(layer);
                    const double layerThickness = std::max(
                        static_cast<double>(stateInOut.layerThicknessMeters[layerIndex][entry.cellIndex]), 0.0);
                    if (!(layerThickness > 0.0)) {
                        continue;
                    }
                    const double removeThickness = std::min(layerThickness, remainingExcavationMeters);
                    const double keepFraction =
                        std::clamp((layerThickness - removeThickness) / layerThickness, 0.0, 1.0);
                    const double takeFraction = 1.0 - keepFraction;
                    const std::uint32_t speciesCount =
                        overlay.readLayerSpecies(stateInOut, layerIndex, entry.cellIndex, cellEntries);

                    std::uint32_t retainedCount = 0U;
                    for (std::uint32_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                        const auto& species = cellEntries[speciesIndex];
                        const double takenThickness = species.thicknessMeters * takeFraction;
                        const double keptThickness = species.thicknessMeters * keepFraction;
                        if (species.speciesKey > 0U && species.speciesKey < maximumIndexedSpeciesKey &&
                            takenThickness > 0.0) {
                            excavatedVolumeBySpecies[species.speciesKey] += takenThickness * cellArea;
                            totalExcavatedVolumeCubicMeters += takenThickness * cellArea;
                        }
                        if (keptThickness > 1.0e-6) {
                            retainedEntries[retainedCount++] = SpeciesThicknessContribution{
                                .speciesKey = species.speciesKey,
                                .thicknessMeters = keptThickness,
                            };
                        }
                    }

                    overlay.commitLayerSpecies(
                        stateInOut, layerIndex, entry.cellIndex,
                        std::span<const SpeciesThicknessContribution>(retainedEntries.data(), retainedCount));
                    remainingExcavationMeters -= removeThickness;
                }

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
                    const double afterAiryMeters =
                        overlay.computeAiryElevation(stateInOut, lookup, entry.cellIndex, mantleDensity);
                    realizedAiryDeltaMeters[slot] += afterAiryMeters - beforeAiryMeters;
                }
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
            }
        }
    }

    overlay.flushIntoState(stateInOut);

    // 3. Shock breccia & O'Neill (2017) radial/annular lithospheric cookie-crack plastic damage.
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

    // 4. Impact melt emplacement and shock waste-heat radiative flux (solid crust AND molten magma oceans).
    if (feedback.hasAnyThermalOrMeltChange) {
        const bool hasMelt = feedback.cellImpactMeltThicknessMeters.size() == cellCount;
        const bool hasFlux = feedback.cellShockHeatFluxWattsPerSquareMeter.size() == cellCount;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (hasMelt && feedback.cellImpactMeltThicknessMeters[cellIndex] > 0.0F) {
                stateInOut.emplacedSurfaceFluidThicknessMeters[cellIndex] +=
                    feedback.cellImpactMeltThicknessMeters[cellIndex];
            }
            if (hasFlux && feedback.cellShockHeatFluxWattsPerSquareMeter[cellIndex] > 0.0F) {
                const double ambientSkin =
                    std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[cellIndex]), 100.0);
                const SurfaceLayerThermalProperties thermalProperties =
                    computeLayerThermalProperties(stateInOut, lookup, surfaceCapLayerIndex, cellIndex);
                const double peakRadiativeTemperatureKelvin =
                    std::max(shockPeakRadiativeTemperatureKelvin, ambientSkin + 250.0);
                const double blackbodyCeiling =
                    thermalProperties.thermalEmissivity * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                    std::max(0.0, computeFourthPower(peakRadiativeTemperatureKelvin) - computeFourthPower(ambientSkin));
                const double realizedFlux = std::min(
                    static_cast<double>(feedback.cellShockHeatFluxWattsPerSquareMeter[cellIndex]), blackbodyCeiling);
                if (realizedFlux > 0.0) {
                    stateInOut.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex] += static_cast<float>(realizedFlux);
                }
            }
        }
    }
}

} // namespace derivean::simulation::crustalSurface
