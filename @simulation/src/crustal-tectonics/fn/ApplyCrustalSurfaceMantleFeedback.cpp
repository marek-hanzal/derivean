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
            for (const auto& entry : columnRecycledRootMasses) {
                if (entry.speciesKey > 0U && entry.massKilograms > 0.0) {
                    extraKeys.push_back(static_cast<std::uint32_t>(entry.speciesKey));
                }
            }
        }

        matter::DenseSpeciesTable table = matter::unpackDenseSpeciesTable(fields, extraKeys);
        const std::size_t speciesCount = table.componentKeys.size();
        bool tableChanged = false;

        // 1. Equal-mass counter-exchange returning delaminated / ablated 2D crustal roots from K-1 into K-2.
        if (hasRecycledRoots && speciesCount > 0U) {
            std::vector<double> preExchangeMantleMasses(speciesCount, 0.0);
            world::CompensatedSum returnedMassSum{};

            for (const auto& entry : columnRecycledRootMasses) {
                if (entry.mantleColumnIndex >= columnCount || !(entry.massKilograms > 0.0) ||
                    !std::isfinite(entry.massKilograms)) {
                    continue;
                }
                const std::size_t speciesIndex =
                    matter::findSpeciesColumnIndex(table, static_cast<std::uint32_t>(entry.speciesKey));
                if (speciesIndex >= speciesCount) {
                    continue;
                }
                const std::uint32_t surfaceCell = world::surfaceCellIndex(entry.mantleColumnIndex, radialLayerCount);
                const std::uint32_t mantleCell =
                    world::columnCellIndex(entry.mantleColumnIndex, upperMantleLayerIndex, radialLayerCount);
                const std::size_t surfaceOffset = static_cast<std::size_t>(surfaceCell) * speciesCount;
                const std::size_t mantleOffset = static_cast<std::size_t>(mantleCell) * speciesCount;

                const double availableSurfaceSpecies = table.cellSpeciesMassesKilograms[surfaceOffset + speciesIndex];
                if (!(availableSurfaceSpecies > 0.0)) {
                    continue;
                }
                double surfaceTotalMass = 0.0;
                double mantleTotalMass = 0.0;
                for (std::size_t slot = 0U; slot < speciesCount; ++slot) {
                    surfaceTotalMass += table.cellSpeciesMassesKilograms[surfaceOffset + slot];
                    const double mantleMass = table.cellSpeciesMassesKilograms[mantleOffset + slot];
                    preExchangeMantleMasses[slot] = mantleMass;
                    mantleTotalMass += mantleMass;
                }
                if (!(surfaceTotalMass > 0.0) || !(mantleTotalMass > 0.0)) {
                    continue;
                }

                const double transferMass =
                    std::min({entry.massKilograms, 0.5 * availableSurfaceSpecies, 0.25 * mantleTotalMass});
                if (!(transferMass > 0.0)) {
                    continue;
                }

                const double surfaceSpecificEnergy = fields.internalEnergyJoules[surfaceCell] / surfaceTotalMass;
                const double mantleSpecificEnergy = fields.internalEnergyJoules[mantleCell] / mantleTotalMass;
                const double returnFraction = transferMass / mantleTotalMass;

                table.cellSpeciesMassesKilograms[surfaceOffset + speciesIndex] -= transferMass;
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
                tableChanged = true;
            }
            summary.recycledRootMassReturnedKilograms = world::combined(returnedMassSum);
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
