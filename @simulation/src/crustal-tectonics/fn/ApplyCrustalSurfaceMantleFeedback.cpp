// Cohesive two-way 2D-to-3D crustal-surface mantle feedback kernel (~585 lines): conservatively materializes
// 2D-formed dense metamorphic roots and subducted oceanic crust from same-family parent/basement silicate in K-1 before
// column-batched equal-mass K-1 <-> K-2 counter-exchange, converts ridge basalt in K-1, injects conserved CEB-26
// external bolide mass and shock thermal energy into outer shell K-1, and applies strictly local non-double-counted
// K-2 <-> K-1 cold-slab thermal exchange with zero non-local trench->ridge energy teleportation.
#include "crustal-tectonics/fn/ApplyCrustalSurfaceMantleFeedback.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalTectonics {
namespace {

// Materializes a 2D-formed non-volatile recycled species deficit (e.g. petrologic eclogite absent from 3D K-1)
// strictly inside K-1 from the same conserved chemical family (direct metamorphic/differentiation parents first,
// then mantle basement, then other non-buoyant same-family rock), conserving total cell mass, conserved chemical
// family mass, internal energy, and conserved-family radiogenic inventory identically.
[[nodiscard]] double materializeDeficitFromSameChemicalFamily(const crustalSurface::SpeciesPropertyLookup& lookup,
                                                              std::uint8_t targetSpeciesKey, std::uint8_t basementKey,
                                                              double requestedDeficitKilograms,
                                                              std::size_t surfaceOffset, std::size_t targetSpeciesIndex,
                                                              matter::DenseSpeciesTable& tableInOut) noexcept {
    if (!(requestedDeficitKilograms > 0.0) || targetSpeciesKey == 0U ||
        targetSpeciesKey >= crustalSurface::maximumIndexedSpeciesKey) {
        return 0.0;
    }
    const auto* targetEquation = lookup.equations[targetSpeciesKey];
    if (targetEquation == nullptr ||
        targetEquation->conservedChemicalFamily == thermodynamics::volatileChemicalFamily ||
        targetEquation->conservedChemicalFamily == thermodynamics::hydrousChemicalFamily ||
        targetEquation->volatileCondensationTemperatureKelvin > 0.0) {
        return 0.0;
    }
    const std::uint32_t targetFamily = targetEquation->conservedChemicalFamily;
    const double mantleDensity = lookup.defaultMantleDensityKilogramsPerCubicMeter;
    const std::size_t speciesCount = tableInOut.componentKeys.size();
    double remainingDeficit = requestedDeficitKilograms;
    double totalMaterialized = 0.0;

    const auto convertFromSlot = [&](std::size_t donorSlot, double maximumFraction) noexcept {
        if (!(remainingDeficit > 0.0) || donorSlot == targetSpeciesIndex || donorSlot >= speciesCount) {
            return;
        }
        const double availableDonor = tableInOut.cellSpeciesMassesKilograms[surfaceOffset + donorSlot];
        if (!(availableDonor > 0.0)) {
            return;
        }
        const double convertible = std::min(remainingDeficit, maximumFraction * availableDonor);
        if (!(convertible > 0.0)) {
            return;
        }
        tableInOut.cellSpeciesMassesKilograms[surfaceOffset + donorSlot] -= convertible;
        tableInOut.cellSpeciesMassesKilograms[surfaceOffset + targetSpeciesIndex] += convertible;
        remainingDeficit -= convertible;
        totalMaterialized += convertible;
    };

    // Tier 1: Direct metamorphic or differentiation parent in the same conserved chemical family (e.g. basalt ->
    // eclogite, forsterite -> basalt).
    for (std::size_t slot = 0U; slot < speciesCount && remainingDeficit > 0.0; ++slot) {
        if (slot == targetSpeciesIndex) {
            continue;
        }
        const std::uint32_t donorKey = tableInOut.componentKeys[slot];
        if (donorKey == 0U || donorKey >= crustalSurface::maximumIndexedSpeciesKey) {
            continue;
        }
        const auto* donorEquation = lookup.equations[donorKey];
        if (donorEquation == nullptr || donorEquation->conservedChemicalFamily != targetFamily ||
            donorEquation->volatileCondensationTemperatureKelvin > 0.0) {
            continue;
        }
        const bool isDirectParent = (donorEquation->metamorphicProductComponent == targetSpeciesKey) ||
                                    (donorEquation->partialMeltProductComponent == targetSpeciesKey);
        if (isDirectParent) {
            convertFromSlot(slot, 0.95);
        }
    }

    // Tier 2: Mantle basement species in the same conserved chemical family (e.g. forsterite).
    if (remainingDeficit > 0.0 && basementKey > 0U && basementKey != targetSpeciesKey &&
        basementKey < crustalSurface::maximumIndexedSpeciesKey && lookup.equations[basementKey] != nullptr &&
        lookup.equations[basementKey]->conservedChemicalFamily == targetFamily) {
        const std::size_t basementSlot =
            matter::findSpeciesColumnIndex(tableInOut, static_cast<std::uint32_t>(basementKey));
        convertFromSlot(basementSlot, 0.50);
    }

    // Tier 3: Other non-volatile, non-buoyant same-family species (preserving buoyant continental crust).
    for (std::size_t slot = 0U; slot < speciesCount && remainingDeficit > 0.0; ++slot) {
        if (slot == targetSpeciesIndex) {
            continue;
        }
        const std::uint32_t donorKey = tableInOut.componentKeys[slot];
        if (donorKey == 0U || donorKey == basementKey || donorKey >= crustalSurface::maximumIndexedSpeciesKey) {
            continue;
        }
        const auto* donorEquation = lookup.equations[donorKey];
        if (donorEquation == nullptr || donorEquation->conservedChemicalFamily != targetFamily ||
            donorEquation->volatileCondensationTemperatureKelvin > 0.0) {
            continue;
        }
        if (crustalSurface::isSpeciesBuoyantEndmember(lookup, static_cast<std::uint8_t>(donorKey), mantleDensity)) {
            continue;
        }
        convertFromSlot(slot, 0.50);
    }

    return totalMaterialized;
}

struct ColumnMassExchangeSummary {
    double requestedMassKilograms = 0.0;
    double returnedMassKilograms = 0.0;
    double residualMassKilograms = 0.0;
    double materializedMassKilograms = 0.0;
    bool tableChanged = false;
};

// Conservatively counter-exchanges equal mass between the outermost shell (K-1) and upper mantle (K-2) for each
// recycled column entry, materializing any 2D-formed species deficit inside K-1 from the same conserved chemical
// family first so total cell mass, conserved chemical family mass, internal energy, and conserved-family radiogenic
// power are preserved identically (< 1e-13).
[[nodiscard]] ColumnMassExchangeSummary applyConservativeColumnCounterExchange(
    std::uint32_t columnCount, std::uint32_t radialLayerCount, std::uint32_t upperMantleLayerIndex,
    const crustalSurface::SpeciesPropertyLookup& lookup, std::uint8_t basementKey,
    std::span<const crustalSurface::ColumnRecycledCrustMass> recycledMasses, matter::DenseSpeciesTable& tableInOut,
    world::MaterialFields& fieldsInOut, std::span<double> columnLocalMantleCoolingJoulesOut = {}) {
    ColumnMassExchangeSummary exchangeSummary{};
    const std::size_t speciesCount = tableInOut.componentKeys.size();
    if (recycledMasses.empty() || speciesCount == 0U) {
        return exchangeSummary;
    }

    std::vector<double> preExchangeMantleMasses(speciesCount, 0.0);
    world::CompensatedSum requestedMassSum{};
    world::CompensatedSum returnedMassSum{};
    world::CompensatedSum residualMassSum{};
    world::CompensatedSum materializedMassSum{};

    std::size_t entryIndex = 0U;
    while (entryIndex < recycledMasses.size()) {
        const std::uint32_t mantleColumnIndex = recycledMasses[entryIndex].mantleColumnIndex;
        std::size_t groupEndIndex = entryIndex + 1U;
        while (groupEndIndex < recycledMasses.size() &&
               recycledMasses[groupEndIndex].mantleColumnIndex == mantleColumnIndex) {
            ++groupEndIndex;
        }

        if (mantleColumnIndex >= columnCount) {
            entryIndex = groupEndIndex;
            continue;
        }

        const std::uint32_t surfaceCell = world::surfaceCellIndex(mantleColumnIndex, radialLayerCount);
        const std::uint32_t mantleCell =
            world::columnCellIndex(mantleColumnIndex, upperMantleLayerIndex, radialLayerCount);
        const std::size_t surfaceOffset = static_cast<std::size_t>(surfaceCell) * speciesCount;
        const std::size_t mantleOffset = static_cast<std::size_t>(mantleCell) * speciesCount;

        // Snapshot pre-exchange K-2 species inventory once per column so simultaneous multi-species return
        // (e.g. basalt + eclogite from the same subducting slab column) returns strictly pre-exchange mantle
        // material upward into K-1 without lifting newly deposited crust back out of K-2.
        double surfaceTotalMass = 0.0;
        double mantleTotalMass = 0.0;
        for (std::size_t slot = 0U; slot < speciesCount; ++slot) {
            surfaceTotalMass += tableInOut.cellSpeciesMassesKilograms[surfaceOffset + slot];
            const double mantleMass = tableInOut.cellSpeciesMassesKilograms[mantleOffset + slot];
            preExchangeMantleMasses[slot] = mantleMass;
            mantleTotalMass += mantleMass;
        }

        if (!(surfaceTotalMass > 0.0) || !(mantleTotalMass > 0.0)) {
            for (std::size_t groupIndex = entryIndex; groupIndex < groupEndIndex; ++groupIndex) {
                const auto& entry = recycledMasses[groupIndex];
                if (entry.massKilograms > 0.0 && std::isfinite(entry.massKilograms)) {
                    world::accumulate(requestedMassSum, entry.massKilograms);
                    world::accumulate(residualMassSum, entry.massKilograms);
                }
            }
            entryIndex = groupEndIndex;
            continue;
        }

        const double surfaceSpecificEnergy = fieldsInOut.internalEnergyJoules[surfaceCell] / surfaceTotalMass;
        const double mantleSpecificEnergy = fieldsInOut.internalEnergyJoules[mantleCell] / mantleTotalMass;
        double remainingColumnTransferCap = std::min(0.25 * mantleTotalMass, 0.50 * surfaceTotalMass);
        double totalColumnTransferMass = 0.0;

        for (std::size_t groupIndex = entryIndex; groupIndex < groupEndIndex; ++groupIndex) {
            const auto& entry = recycledMasses[groupIndex];
            if (!(entry.massKilograms > 0.0) || !std::isfinite(entry.massKilograms)) {
                continue;
            }
            world::accumulate(requestedMassSum, entry.massKilograms);
            const std::size_t speciesIndex =
                matter::findSpeciesColumnIndex(tableInOut, static_cast<std::uint32_t>(entry.speciesKey));
            if (speciesIndex >= speciesCount) {
                world::accumulate(residualMassSum, entry.massKilograms);
                continue;
            }

            const double cappedRequestMass = std::min(entry.massKilograms, remainingColumnTransferCap);
            double availableSurfaceSpecies = tableInOut.cellSpeciesMassesKilograms[surfaceOffset + speciesIndex];
            double materializedMass = 0.0;
            if (availableSurfaceSpecies < cappedRequestMass) {
                materializedMass = materializeDeficitFromSameChemicalFamily(lookup, entry.speciesKey, basementKey,
                                                                            cappedRequestMass - availableSurfaceSpecies,
                                                                            surfaceOffset, speciesIndex, tableInOut);
                if (materializedMass > 0.0) {
                    availableSurfaceSpecies = tableInOut.cellSpeciesMassesKilograms[surfaceOffset + speciesIndex];
                    exchangeSummary.tableChanged = true;
                }
            }

            const double transferMass = std::min(cappedRequestMass, availableSurfaceSpecies);
            if (!(transferMass > 0.0)) {
                world::accumulate(residualMassSum, entry.massKilograms);
                continue;
            }

            tableInOut.cellSpeciesMassesKilograms[surfaceOffset + speciesIndex] =
                std::max(0.0, tableInOut.cellSpeciesMassesKilograms[surfaceOffset + speciesIndex] - transferMass);
            tableInOut.cellSpeciesMassesKilograms[mantleOffset + speciesIndex] += transferMass;
            remainingColumnTransferCap = std::max(0.0, remainingColumnTransferCap - transferMass);
            totalColumnTransferMass += transferMass;
            world::accumulate(returnedMassSum, transferMass);
            world::accumulate(materializedMassSum, materializedMass);
            world::accumulate(residualMassSum, std::max(0.0, entry.massKilograms - transferMass));
            exchangeSummary.tableChanged = true;
        }

        if (totalColumnTransferMass > 0.0) {
            const double returnFraction = totalColumnTransferMass / mantleTotalMass;
            for (std::size_t slot = 0U; slot < speciesCount; ++slot) {
                const double upwardMass = returnFraction * preExchangeMantleMasses[slot];
                if (upwardMass > 0.0) {
                    tableInOut.cellSpeciesMassesKilograms[mantleOffset + slot] =
                        std::max(0.0, tableInOut.cellSpeciesMassesKilograms[mantleOffset + slot] - upwardMass);
                    tableInOut.cellSpeciesMassesKilograms[surfaceOffset + slot] += upwardMass;
                }
            }

            const double netSurfaceEnergyDelta =
                totalColumnTransferMass * (mantleSpecificEnergy - surfaceSpecificEnergy);
            fieldsInOut.internalEnergyJoules[surfaceCell] += netSurfaceEnergyDelta;
            fieldsInOut.internalEnergyJoules[mantleCell] -= netSurfaceEnergyDelta;
            if (netSurfaceEnergyDelta > 0.0 && mantleColumnIndex < columnLocalMantleCoolingJoulesOut.size()) {
                columnLocalMantleCoolingJoulesOut[mantleColumnIndex] += netSurfaceEnergyDelta;
            }
        }

        entryIndex = groupEndIndex;
    }

    exchangeSummary.requestedMassKilograms = world::combined(requestedMassSum);
    exchangeSummary.returnedMassKilograms = world::combined(returnedMassSum);
    exchangeSummary.residualMassKilograms = world::combined(residualMassSum);
    exchangeSummary.materializedMassKilograms = world::combined(materializedMassSum);
    return exchangeSummary;
}

} // namespace

std::expected<CrustalSurfaceMantleFeedbackSummary, std::string> applyCrustalSurfaceMantleFeedback(
    world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> columnHorizontalDivergencesPerSecond,
    std::span<const crustalSurface::ColumnRecycledCrustMass> columnRecycledRootMasses,
    std::span<const double> columnRidgeAccretedBasaltMassKilograms,
    std::span<const double> columnColdSlabThermalDeficitJoules,
    std::span<const crustalSurface::ColumnRecycledCrustMass> columnSubductionRecycledMasses,
    std::span<const crustalSurface::ColumnRecycledCrustMass> columnImpactorAccretedMasses,
    std::span<const double> columnImpactShockThermalEnergyJoules) {
    (void)columnHorizontalDivergencesPerSecond;
    CrustalSurfaceMantleFeedbackSummary summary{};
    if (!fields.grid || fields.radialLayerCount == 0U) {
        return summary;
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const bool hasUpperMantleLayer = radialLayerCount >= 2U;
    const std::uint32_t upperMantleLayerIndex = hasUpperMantleLayer ? (radialLayerCount - 2U) : 0U;

    const bool hasRecycledRoots = hasUpperMantleLayer && !columnRecycledRootMasses.empty();
    const bool hasSubductionRecycled = hasUpperMantleLayer && !columnSubductionRecycledMasses.empty();
    const bool hasRidgeAccretion =
        columnRidgeAccretedBasaltMassKilograms.size() == columnCount &&
        std::ranges::any_of(columnRidgeAccretedBasaltMassKilograms, [](double mass) noexcept {
            return mass > 0.0;
        });
    const bool hasImpactorAccretion = std::ranges::any_of(columnImpactorAccretedMasses, [](const auto& entry) noexcept {
        return entry.speciesKey > 0U && entry.massKilograms > 0.0 && std::isfinite(entry.massKilograms);
    });
    const bool hasImpactShockThermal =
        columnImpactShockThermalEnergyJoules.size() == columnCount &&
        std::ranges::any_of(columnImpactShockThermalEnergyJoules, [](double energy) noexcept {
            return energy > 0.0 && std::isfinite(energy);
        });

    std::vector<double> columnSubductionCounterCoolingJoules;
    if (hasSubductionRecycled) {
        columnSubductionCounterCoolingJoules.assign(columnCount, 0.0);
    }

    if (hasRecycledRoots || hasSubductionRecycled || hasRidgeAccretion || hasImpactorAccretion) {
        const crustalSurface::SpeciesPropertyLookup lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
        const std::uint8_t basementKey = lookup.defaultMantleSpeciesKey;
        const thermodynamics::MaterialEquationOfState* basementEquation =
            (basementKey > 0U && basementKey < crustalSurface::maximumIndexedSpeciesKey) ? lookup.equations[basementKey]
                                                                                         : nullptr;
        const std::uint32_t ridgeProductKey =
            (basementEquation != nullptr && basementEquation->partialMeltProductComponent > 0U &&
             basementEquation->partialMeltProductComponent < crustalSurface::maximumIndexedSpeciesKey &&
             lookup.equations[basementEquation->partialMeltProductComponent] != nullptr &&
             lookup.equations[basementEquation->partialMeltProductComponent]->conservedChemicalFamily ==
                 basementEquation->conservedChemicalFamily)
                ? basementEquation->partialMeltProductComponent
                : 0U;

        std::vector<std::uint32_t> extraKeys;
        if (hasRidgeAccretion && basementKey > 0U && ridgeProductKey > 0U) {
            extraKeys.push_back(static_cast<std::uint32_t>(basementKey));
            extraKeys.push_back(ridgeProductKey);
        }
        if (hasRecycledRoots || hasSubductionRecycled) {
            if (basementKey > 0U) {
                extraKeys.push_back(static_cast<std::uint32_t>(basementKey));
            }
            for (const auto& entry : columnRecycledRootMasses) {
                if (entry.speciesKey > 0U && entry.massKilograms > 0.0) {
                    extraKeys.push_back(static_cast<std::uint32_t>(entry.speciesKey));
                }
            }
            for (const auto& entry : columnSubductionRecycledMasses) {
                if (entry.speciesKey > 0U && entry.massKilograms > 0.0) {
                    extraKeys.push_back(static_cast<std::uint32_t>(entry.speciesKey));
                }
            }
        }
        if (hasImpactorAccretion) {
            for (const auto& entry : columnImpactorAccretedMasses) {
                if (entry.speciesKey > 0U && entry.massKilograms > 0.0 && std::isfinite(entry.massKilograms)) {
                    extraKeys.push_back(static_cast<std::uint32_t>(entry.speciesKey));
                }
            }
        }

        matter::DenseSpeciesTable table = matter::unpackDenseSpeciesTable(fields, extraKeys);
        const std::size_t speciesCount = table.componentKeys.size();
        bool tableChanged = false;

        // 1. Equal-mass counter-exchange returning delaminated / thermally ablated 2D crustal roots from K-1 into K-2.
        if (hasRecycledRoots) {
            const ColumnMassExchangeSummary rootExchange =
                applyConservativeColumnCounterExchange(columnCount, radialLayerCount, upperMantleLayerIndex, lookup,
                                                       basementKey, columnRecycledRootMasses, table, fields);
            summary.recycledRootMassRequestedKilograms = rootExchange.requestedMassKilograms;
            summary.recycledRootMassReturnedKilograms = rootExchange.returnedMassKilograms;
            summary.recycledRootMassResidualKilograms = rootExchange.residualMassKilograms;
            summary.recycledRootMassMaterializedKilograms = rootExchange.materializedMassKilograms;
            tableChanged = tableChanged || rootExchange.tableChanged;
        }

        // 2. Equal-mass counter-exchange returning ordinary subducted oceanic crust past the volcanic arc into K-2.
        if (hasSubductionRecycled) {
            const ColumnMassExchangeSummary subductionExchange = applyConservativeColumnCounterExchange(
                columnCount, radialLayerCount, upperMantleLayerIndex, lookup, basementKey,
                columnSubductionRecycledMasses, table, fields, columnSubductionCounterCoolingJoules);
            summary.subductionRecycledMassRequestedKilograms = subductionExchange.requestedMassKilograms;
            summary.subductionRecycledMassReturnedKilograms = subductionExchange.returnedMassKilograms;
            summary.subductionRecycledMassResidualKilograms = subductionExchange.residualMassKilograms;
            summary.subductionRecycledMassMaterializedKilograms = subductionExchange.materializedMassKilograms;
            tableChanged = tableChanged || subductionExchange.tableChanged;
        }

        // 3. Conservative silicate-family conversion of mantle basement into decompression ridge basalt inside K-1.
        if (hasRidgeAccretion && basementKey > 0U && ridgeProductKey > 0U) {
            const std::size_t basementIndex =
                matter::findSpeciesColumnIndex(table, static_cast<std::uint32_t>(basementKey));
            const std::size_t productIndex = matter::findSpeciesColumnIndex(table, ridgeProductKey);
            if (basementIndex < speciesCount && productIndex < speciesCount) {
                world::CompensatedSum convertedMassSum{};
                for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
                    const double requestedMass = columnRidgeAccretedBasaltMassKilograms[columnIndex];
                    if (!(requestedMass > 0.0) || !std::isfinite(requestedMass)) {
                        continue;
                    }
                    const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
                    const std::size_t surfaceOffset = static_cast<std::size_t>(surfaceCell) * speciesCount;
                    const double availableBasement = table.cellSpeciesMassesKilograms[surfaceOffset + basementIndex];
                    const double convertedMass = std::min(requestedMass, 0.85 * availableBasement);
                    if (!(convertedMass > 0.0)) {
                        continue;
                    }
                    table.cellSpeciesMassesKilograms[surfaceOffset + basementIndex] -= convertedMass;
                    table.cellSpeciesMassesKilograms[surfaceOffset + productIndex] += convertedMass;
                    world::accumulate(convertedMassSum, convertedMass);
                    tableChanged = true;
                }
                summary.ridgeBasaltConvertedMassKilograms = world::combined(convertedMassSum);
            }
        }

        // 3b. CEB-26: Conservatively inject external accreted bolide species mass into the outermost 3D shell (K-1)
        //     and expand outer-shell volume by the accreted species reference volume before hydrostatic relaxation.
        std::vector<double> columnImpactorAddedVolumeCubicMeters;
        if (hasImpactorAccretion) {
            columnImpactorAddedVolumeCubicMeters.assign(columnCount, 0.0);
            world::CompensatedSum externalTotalMassSum{};
            world::CompensatedSum externalMetallicMassSum{};
            world::CompensatedSum externalSilicateMassSum{};
            world::CompensatedSum externalVolatileMassSum{};
            world::CompensatedSum externalHydrousMassSum{};
            for (const auto& entry : columnImpactorAccretedMasses) {
                if (entry.mantleColumnIndex >= columnCount || entry.speciesKey == 0U || !(entry.massKilograms > 0.0) ||
                    !std::isfinite(entry.massKilograms)) {
                    continue;
                }
                const std::size_t speciesIndex =
                    matter::findSpeciesColumnIndex(table, static_cast<std::uint32_t>(entry.speciesKey));
                if (speciesIndex >= speciesCount) {
                    continue;
                }
                const std::uint32_t surfaceCell = world::surfaceCellIndex(entry.mantleColumnIndex, radialLayerCount);
                const std::size_t surfaceOffset = static_cast<std::size_t>(surfaceCell) * speciesCount;
                table.cellSpeciesMassesKilograms[surfaceOffset + speciesIndex] += entry.massKilograms;
                const double referenceDensity = crustalSurface::speciesReferenceDensity(lookup, entry.speciesKey);
                columnImpactorAddedVolumeCubicMeters[entry.mantleColumnIndex] +=
                    entry.massKilograms / std::max(referenceDensity, 1.0);
                world::accumulate(externalTotalMassSum, entry.massKilograms);
                const auto* equation = (entry.speciesKey < crustalSurface::maximumIndexedSpeciesKey)
                                           ? lookup.equations[entry.speciesKey]
                                           : nullptr;
                if (equation != nullptr) {
                    if (equation->conservedChemicalFamily == thermodynamics::metallicChemicalFamily) {
                        world::accumulate(externalMetallicMassSum, entry.massKilograms);
                    } else if (equation->conservedChemicalFamily == thermodynamics::silicateChemicalFamily) {
                        world::accumulate(externalSilicateMassSum, entry.massKilograms);
                    } else if (equation->conservedChemicalFamily == thermodynamics::volatileChemicalFamily) {
                        world::accumulate(externalVolatileMassSum, entry.massKilograms);
                    } else if (equation->conservedChemicalFamily == thermodynamics::hydrousChemicalFamily) {
                        world::accumulate(externalHydrousMassSum, entry.massKilograms);
                    }
                }
                tableChanged = true;
            }
            summary.externalImpactorMassKilograms = world::combined(externalTotalMassSum);
            summary.externalImpactorMetallicMassKilograms = world::combined(externalMetallicMassSum);
            summary.externalImpactorSilicateMassKilograms = world::combined(externalSilicateMassSum);
            summary.externalImpactorVolatileMassKilograms = world::combined(externalVolatileMassSum);
            summary.externalImpactorHydrousMassKilograms = world::combined(externalHydrousMassSum);
        }

        if (tableChanged) {
            if (auto repacked = matter::repackDenseSpeciesTable(table, fields, "Crustal surface mantle feedback");
                !repacked) {
                return std::unexpected(std::move(repacked.error()));
            }
            if (!columnImpactorAddedVolumeCubicMeters.empty()) {
                for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
                    const double addedVolume = columnImpactorAddedVolumeCubicMeters[columnIndex];
                    if (!(addedVolume > 0.0)) {
                        continue;
                    }
                    const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
                    const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                    if (!(solidAngle > 0.0)) {
                        continue;
                    }
                    const double innerRadius = fields.innerRadiusMeters[surfaceCell];
                    const double nextVolume = fields.volumeCubicMeters[surfaceCell] + addedVolume;
                    const double outerRadius =
                        std::cbrt(innerRadius * innerRadius * innerRadius + (3.0 * nextVolume) / solidAngle);
                    fields.outerRadiusMeters[surfaceCell] = outerRadius;
                    fields.surfaceRadiusMeters[columnIndex] = outerRadius;
                    fields.volumeCubicMeters[surfaceCell] =
                        world::columnCellVolumeCubicMeters(solidAngle, innerRadius, outerRadius);
                    fields.centroidMeters[surfaceCell] =
                        core::scaleVector(grid.cellDirections[columnIndex],
                                          world::columnCellCentroidRadiusMeters(innerRadius, outerRadius));
                }
            }
            summary.fieldsModified = true;
        }
    }

    // 4. Strictly local non-double-counted cold-slab K-2 <-> K-1 thermal exchange (zero non-local trench->ridge
    //    energy teleportation): deducts the cooling already realized locally by subduction counter-exchange in Step 2,
    //    then exchanges only the remaining cold lithospheric-mantle thermal deficit between K-2 and K-1 within the
    //    same column, bounded by passive overturn equilibrium u_{K-2}' >= u_{K-1}' and exact per-column energy balance.
    if (hasUpperMantleLayer) {
        world::CompensatedSum totalLocalCoolingSum{};
        const bool hasSlabDeficits = columnColdSlabThermalDeficitJoules.size() == columnCount;
        bool localThermalExchangeApplied = false;
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const double alreadyAppliedLocalCooling =
                columnIndex < columnSubductionCounterCoolingJoules.size()
                    ? std::max(columnSubductionCounterCoolingJoules[columnIndex], 0.0)
                    : 0.0;
            if (alreadyAppliedLocalCooling > 0.0) {
                world::accumulate(totalLocalCoolingSum, alreadyAppliedLocalCooling);
            }
            if (!hasSlabDeficits) {
                continue;
            }
            const double requestedCooling = columnColdSlabThermalDeficitJoules[columnIndex];
            if (!(requestedCooling > alreadyAppliedLocalCooling) || !std::isfinite(requestedCooling)) {
                continue;
            }
            const double remainingLocalDeficit = requestedCooling - alreadyAppliedLocalCooling;
            const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
            const std::uint32_t mantleCell =
                world::columnCellIndex(columnIndex, upperMantleLayerIndex, radialLayerCount);
            const double surfaceMass = world::cellMassKilograms(fields, surfaceCell);
            const double mantleMass = world::cellMassKilograms(fields, mantleCell);
            const double surfaceEnergy = fields.internalEnergyJoules[surfaceCell];
            const double mantleEnergy = fields.internalEnergyJoules[mantleCell];
            if (!(surfaceMass > 0.0) || !(mantleMass > 0.0) || !(mantleEnergy > 0.0) || !(surfaceEnergy >= 0.0)) {
                continue;
            }
            const double surfaceSpecificEnergy = surfaceEnergy / surfaceMass;
            const double mantleSpecificEnergy = mantleEnergy / mantleMass;
            if (!(mantleSpecificEnergy > surfaceSpecificEnergy)) {
                continue;
            }
            const double equilibriumTransferCap = ((surfaceMass * mantleMass) / (surfaceMass + mantleMass)) *
                                                  (mantleSpecificEnergy - surfaceSpecificEnergy);
            const double maximumCellCooling = 0.15 * mantleEnergy;
            const double appliedAdditionalCooling =
                std::min({remainingLocalDeficit, maximumCellCooling, equilibriumTransferCap});
            if (!(appliedAdditionalCooling > 0.0)) {
                continue;
            }
            fields.internalEnergyJoules[mantleCell] -= appliedAdditionalCooling;
            fields.internalEnergyJoules[surfaceCell] += appliedAdditionalCooling;
            world::accumulate(totalLocalCoolingSum, appliedAdditionalCooling);
            localThermalExchangeApplied = true;
        }
        summary.appliedColdSlabCoolingEnergyJoules = world::combined(totalLocalCoolingSum);
        if (localThermalExchangeApplied) {
            summary.fieldsModified = true;
        }
    }

    // 5. CEB-26: Conservatively inject external bolide shock thermal energy (impact melt enthalpy + residual shock
    //    heat) into the outermost 3D shell (K-1) of MaterialFields and record the exact compensated external total.
    if (hasImpactShockThermal) {
        world::CompensatedSum externalImpactThermalEnergySum{};
        bool impactThermalApplied = false;
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const double shockEnergyJoules = columnImpactShockThermalEnergyJoules[columnIndex];
            if (!(shockEnergyJoules > 0.0) || !std::isfinite(shockEnergyJoules)) {
                continue;
            }
            const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
            fields.internalEnergyJoules[surfaceCell] += shockEnergyJoules;
            world::accumulate(externalImpactThermalEnergySum, shockEnergyJoules);
            impactThermalApplied = true;
        }
        summary.externalImpactThermalEnergyJoules = world::combined(externalImpactThermalEnergySum);
        if (impactThermalApplied) {
            summary.fieldsModified = true;
        }
    }

    return summary;
}

} // namespace derivean::simulation::crustalTectonics
