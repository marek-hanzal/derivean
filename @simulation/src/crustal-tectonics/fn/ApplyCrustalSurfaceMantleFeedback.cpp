// Cohesive two-way 2D-to-3D crustal-surface mantle feedback kernel (~370 lines): conservatively materializes
// 2D-formed dense metamorphic roots (e.g. eclogite) from same-family parent/basement silicate in K-1 before
// equal-mass K-1 <-> K-2 counter-exchange, converts ridge basalt in K-1, and balances cold-slab K-2 cooling.
#include "crustal-tectonics/fn/ApplyCrustalSurfaceMantleFeedback.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"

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

} // namespace

std::expected<CrustalSurfaceMantleFeedbackSummary, std::string> applyCrustalSurfaceMantleFeedback(
    world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> columnHorizontalDivergencesPerSecond,
    std::span<const crustalSurface::ColumnRecycledCrustMass> columnRecycledRootMasses,
    std::span<const double> columnRidgeAccretedBasaltMassKilograms,
    std::span<const double> columnColdSlabThermalDeficitJoules) {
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
    const bool hasRidgeAccretion =
        columnRidgeAccretedBasaltMassKilograms.size() == columnCount &&
        std::ranges::any_of(columnRidgeAccretedBasaltMassKilograms, [](double mass) noexcept {
            return mass > 0.0;
        });

    if (hasRecycledRoots || hasRidgeAccretion) {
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
        if (hasRecycledRoots) {
            if (basementKey > 0U) {
                extraKeys.push_back(static_cast<std::uint32_t>(basementKey));
            }
            for (const auto& entry : columnRecycledRootMasses) {
                if (entry.speciesKey > 0U && entry.massKilograms > 0.0) {
                    extraKeys.push_back(static_cast<std::uint32_t>(entry.speciesKey));
                }
            }
        }

        matter::DenseSpeciesTable table = matter::unpackDenseSpeciesTable(fields, extraKeys);
        const std::size_t speciesCount = table.componentKeys.size();
        bool tableChanged = false;

        // 1. Equal-mass counter-exchange returning delaminated / ablated 2D crustal roots from K-1 into K-2,
        //    conservatively materializing 2D-formed dense metamorphic products (e.g. eclogite) from parent/basement
        //    silicate in K-1 before exchange so recycled dense roots never stall at zero 3D inventory.
        if (hasRecycledRoots && speciesCount > 0U) {
            std::vector<double> preExchangeMantleMasses(speciesCount, 0.0);
            world::CompensatedSum requestedMassSum{};
            world::CompensatedSum returnedMassSum{};
            world::CompensatedSum residualMassSum{};
            world::CompensatedSum materializedMassSum{};

            for (const auto& entry : columnRecycledRootMasses) {
                if (entry.mantleColumnIndex >= columnCount || !(entry.massKilograms > 0.0) ||
                    !std::isfinite(entry.massKilograms)) {
                    continue;
                }
                world::accumulate(requestedMassSum, entry.massKilograms);
                const std::size_t speciesIndex =
                    matter::findSpeciesColumnIndex(table, static_cast<std::uint32_t>(entry.speciesKey));
                if (speciesIndex >= speciesCount) {
                    world::accumulate(residualMassSum, entry.massKilograms);
                    continue;
                }
                const std::uint32_t surfaceCell = world::surfaceCellIndex(entry.mantleColumnIndex, radialLayerCount);
                const std::uint32_t mantleCell =
                    world::columnCellIndex(entry.mantleColumnIndex, upperMantleLayerIndex, radialLayerCount);
                const std::size_t surfaceOffset = static_cast<std::size_t>(surfaceCell) * speciesCount;
                const std::size_t mantleOffset = static_cast<std::size_t>(mantleCell) * speciesCount;

                double surfaceTotalMass = 0.0;
                double mantleTotalMass = 0.0;
                for (std::size_t slot = 0U; slot < speciesCount; ++slot) {
                    surfaceTotalMass += table.cellSpeciesMassesKilograms[surfaceOffset + slot];
                    const double mantleMass = table.cellSpeciesMassesKilograms[mantleOffset + slot];
                    preExchangeMantleMasses[slot] = mantleMass;
                    mantleTotalMass += mantleMass;
                }
                if (!(surfaceTotalMass > 0.0) || !(mantleTotalMass > 0.0)) {
                    world::accumulate(residualMassSum, entry.massKilograms);
                    continue;
                }

                const double cappedRequestMass =
                    std::min({entry.massKilograms, 0.25 * mantleTotalMass, 0.50 * surfaceTotalMass});
                double availableSurfaceSpecies = table.cellSpeciesMassesKilograms[surfaceOffset + speciesIndex];
                double materializedMass = 0.0;
                if (availableSurfaceSpecies < cappedRequestMass) {
                    materializedMass = materializeDeficitFromSameChemicalFamily(
                        lookup, entry.speciesKey, basementKey, cappedRequestMass - availableSurfaceSpecies,
                        surfaceOffset, speciesIndex, table);
                    if (materializedMass > 0.0) {
                        availableSurfaceSpecies = table.cellSpeciesMassesKilograms[surfaceOffset + speciesIndex];
                        tableChanged = true;
                    }
                }

                const double transferMass = std::min(cappedRequestMass, availableSurfaceSpecies);
                if (!(transferMass > 0.0)) {
                    world::accumulate(residualMassSum, entry.massKilograms);
                    continue;
                }

                const double surfaceSpecificEnergy = fields.internalEnergyJoules[surfaceCell] / surfaceTotalMass;
                const double mantleSpecificEnergy = fields.internalEnergyJoules[mantleCell] / mantleTotalMass;
                const double returnFraction = transferMass / mantleTotalMass;

                table.cellSpeciesMassesKilograms[surfaceOffset + speciesIndex] =
                    std::max(0.0, table.cellSpeciesMassesKilograms[surfaceOffset + speciesIndex] - transferMass);
                table.cellSpeciesMassesKilograms[mantleOffset + speciesIndex] += transferMass;
                for (std::size_t slot = 0U; slot < speciesCount; ++slot) {
                    const double upwardMass = returnFraction * preExchangeMantleMasses[slot];
                    if (upwardMass > 0.0) {
                        table.cellSpeciesMassesKilograms[mantleOffset + slot] =
                            std::max(0.0, table.cellSpeciesMassesKilograms[mantleOffset + slot] - upwardMass);
                        table.cellSpeciesMassesKilograms[surfaceOffset + slot] += upwardMass;
                    }
                }

                const double netSurfaceEnergyDelta = transferMass * (mantleSpecificEnergy - surfaceSpecificEnergy);
                fields.internalEnergyJoules[surfaceCell] += netSurfaceEnergyDelta;
                fields.internalEnergyJoules[mantleCell] -= netSurfaceEnergyDelta;
                world::accumulate(returnedMassSum, transferMass);
                world::accumulate(materializedMassSum, materializedMass);
                world::accumulate(residualMassSum, std::max(0.0, entry.massKilograms - transferMass));
                tableChanged = true;
            }
            summary.recycledRootMassRequestedKilograms = world::combined(requestedMassSum);
            summary.recycledRootMassReturnedKilograms = world::combined(returnedMassSum);
            summary.recycledRootMassResidualKilograms = world::combined(residualMassSum);
            summary.recycledRootMassMaterializedKilograms = world::combined(materializedMassSum);
        }

        // 2. Conservative silicate-family conversion of mantle basement into decompression ridge basalt inside K-1.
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

        if (tableChanged) {
            if (auto repacked = matter::repackDenseSpeciesTable(table, fields, "Crustal surface mantle feedback");
                !repacked) {
                return std::unexpected(std::move(repacked.error()));
            }
            summary.fieldsModified = true;
        }
    }

    // 3. Two-way cold-slab thermal feedback into 3D upper mantle (layer K-2), balanced conservatively across
    //    diverging surface upwelling columns so total planetary internal energy is preserved identically.
    if (hasUpperMantleLayer && columnColdSlabThermalDeficitJoules.size() == columnCount) {
        world::CompensatedSum totalCoolingSum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const double requestedCooling = columnColdSlabThermalDeficitJoules[columnIndex];
            if (!(requestedCooling > 0.0) || !std::isfinite(requestedCooling)) {
                continue;
            }
            const std::uint32_t mantleCell =
                world::columnCellIndex(columnIndex, upperMantleLayerIndex, radialLayerCount);
            const double maximumCellCooling = 0.15 * std::max(fields.internalEnergyJoules[mantleCell], 0.0);
            const double appliedCooling = std::min(requestedCooling, maximumCellCooling);
            if (!(appliedCooling > 0.0)) {
                continue;
            }
            fields.internalEnergyJoules[mantleCell] -= appliedCooling;
            world::accumulate(totalCoolingSum, appliedCooling);
        }

        const double totalAppliedCooling = world::combined(totalCoolingSum);
        if (totalAppliedCooling > 0.0) {
            std::vector<double> returnWeights(columnCount, 0.0);
            world::CompensatedSum weightSum{};
            const bool hasDivergences = columnHorizontalDivergencesPerSecond.size() == columnCount;
            if (hasDivergences) {
                for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
                    const double divergence = columnHorizontalDivergencesPerSecond[columnIndex];
                    if (divergence > 0.0) {
                        const double area = world::radialFaceAreaSquareMeters(
                            grid.cellSolidAnglesSteradians[columnIndex], fields.surfaceRadiusMeters[columnIndex]);
                        const double weight = divergence * std::max(area, 0.0);
                        returnWeights[columnIndex] = weight;
                        world::accumulate(weightSum, weight);
                    }
                }
            }
            double totalWeight = world::combined(weightSum);
            if (!(totalWeight > 0.0)) {
                weightSum = {};
                for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
                    const double area = world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[columnIndex],
                                                                          fields.surfaceRadiusMeters[columnIndex]);
                    returnWeights[columnIndex] = std::max(area, 0.0);
                    world::accumulate(weightSum, returnWeights[columnIndex]);
                }
                totalWeight = world::combined(weightSum);
            }
            if (totalWeight > 0.0) {
                for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
                    if (returnWeights[columnIndex] > 0.0) {
                        const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
                        fields.internalEnergyJoules[surfaceCell] +=
                            totalAppliedCooling * (returnWeights[columnIndex] / totalWeight);
                    }
                }
            }
            summary.appliedColdSlabCoolingEnergyJoules = totalAppliedCooling;
            summary.fieldsModified = true;
        }
    }

    return summary;
}

} // namespace derivean::simulation::crustalTectonics
