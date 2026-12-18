#include "crustal-surface/fn/CrustalHydrationHelpers.hpp"

#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>

namespace derivean::simulation::crustalSurface {

void ensureLayerBoundWaterStorageInitialized(CrustalSurfaceState& stateInOut, std::uint32_t cellCount) {
    for (std::uint32_t layerIndex = 0U; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
        if (stateInOut.layerBoundWaterMassPerSquareMeter[layerIndex].size() != cellCount) {
            stateInOut.layerBoundWaterMassPerSquareMeter[layerIndex].assign(cellCount, 0.0F);
        }
    }
}

bool hasInitializedLayerBoundWaterStorage(const CrustalSurfaceState& state, std::uint32_t cellCount) noexcept {
    if (cellCount == 0U) {
        return false;
    }
    for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
        if (state.layerBoundWaterMassPerSquareMeter[layerIndex].size() != cellCount) {
            return false;
        }
    }
    return true;
}

double readCellLayerBoundWaterMassPerSquareMeter(const CrustalSurfaceState& state, std::uint32_t layerIndex,
                                                 std::uint32_t cellIndex) noexcept {
    if (layerIndex >= crustalStratigraphyLayerCount ||
        cellIndex >= state.layerBoundWaterMassPerSquareMeter[layerIndex].size()) {
        return 0.0;
    }
    return std::max(static_cast<double>(state.layerBoundWaterMassPerSquareMeter[layerIndex][cellIndex]), 0.0);
}

double computeCellTotalBoundWaterMassPerSquareMeter(const CrustalSurfaceState& state,
                                                    std::uint32_t cellIndex) noexcept {
    double totalWaterPerArea = 0.0;
    for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
        totalWaterPerArea += readCellLayerBoundWaterMassPerSquareMeter(state, layerIndex, cellIndex);
    }
    return totalWaterPerArea;
}

BoundWaterSeedSummary seedHydratedOceanicCrustBoundWater(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                         const SpeciesPropertyLookup& lookup,
                                                         double targetWaterWeightPercent,
                                                         CrustalSurfaceState& stateInOut,
                                                         double fallbackOceanicThicknessMeters,
                                                         bool hydrateBuoyantCrustCells) {
    BoundWaterSeedSummary summary{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || stateInOut.cellCount != cellCount) {
        return summary;
    }
    for (std::uint32_t layerIndex = 0U; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
        stateInOut.layerBoundWaterMassPerSquareMeter[layerIndex].assign(cellCount, 0.0F);
    }
    stateInOut.totalDegassedWaterMassKilograms = 0.0;
    stateInOut.totalMantleRecycledWaterMassKilograms = 0.0;
    if (!std::isfinite(targetWaterWeightPercent) || !(targetWaterWeightPercent > 0.0)) {
        return summary;
    }

    const double waterMassFraction = 0.01 * targetWaterWeightPercent;
    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquaredSquareMeters = planetRadiusMeters * planetRadiusMeters;
    const double mantleDensity = std::max(lookup.defaultMantleDensityKilogramsPerCubicMeter, 1.0);
    const double referenceOceanicDensity =
        speciesReferenceDensity(lookup, static_cast<std::uint8_t>(thermodynamics::basaltComponent));
    constexpr double buoyantContinentExclusionThresholdMeters = 5000.0;

    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> entries{};
    world::CompensatedSum seededWaterSum{};

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double buoyantThicknessMeters =
            computeCellBuoyantDifferentiatedThicknessMeters(stateInOut, lookup, cellIndex, mantleDensity);
        if (!hydrateBuoyantCrustCells && buoyantThicknessMeters > buoyantContinentExclusionThresholdMeters) {
            continue;
        }

        double totalHostRockMassPerSquareMeter = 0.0;
        std::array<double, crustalStratigraphyLayerCount> layerHostRockMassPerSquareMeter{};
        for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex <= surfaceCapLayerIndex; ++layerIndex) {
            if (!hydrateBuoyantCrustCells && layerIndex == upperCrustLayerIndex) {
                continue;
            }
            if (!(stateInOut.layerThicknessMeters[layerIndex][cellIndex] > 0.0F)) {
                continue;
            }
            const std::uint32_t entryCount = readLayerSpeciesThicknesses(stateInOut, layerIndex, cellIndex, entries);
            double layerMass = 0.0;
            for (std::uint32_t slot = 0U; slot < entryCount; ++slot) {
                const std::uint8_t key = entries[slot].speciesKey;
                const double thickness = entries[slot].thicknessMeters;
                if (key == 0U || key >= maximumIndexedSpeciesKey || !(thickness > 0.0) ||
                    lookup.equations[key] == nullptr) {
                    continue;
                }
                const auto& equation = *lookup.equations[key];
                if (equation.conservedChemicalFamily == thermodynamics::volatileChemicalFamily ||
                    equation.conservedChemicalFamily == thermodynamics::hydrousChemicalFamily ||
                    equation.volatileCondensationTemperatureKelvin > 0.0) {
                    continue;
                }
                layerMass += thickness * speciesReferenceDensity(lookup, key);
            }
            layerHostRockMassPerSquareMeter[layerIndex] = layerMass;
            totalHostRockMassPerSquareMeter += layerMass;
        }
        if (!(totalHostRockMassPerSquareMeter > 0.0) && fallbackOceanicThicknessMeters > 0.0) {
            layerHostRockMassPerSquareMeter[lowerCrustLayerIndex] =
                fallbackOceanicThicknessMeters * referenceOceanicDensity;
            totalHostRockMassPerSquareMeter = layerHostRockMassPerSquareMeter[lowerCrustLayerIndex];
        }
        if (!(totalHostRockMassPerSquareMeter > 0.0)) {
            continue;
        }
        const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        bool cellHydrated = false;
        for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex <= surfaceCapLayerIndex; ++layerIndex) {
            const float layerWaterPerAreaFloat =
                static_cast<float>(waterMassFraction * layerHostRockMassPerSquareMeter[layerIndex]);
            if (layerWaterPerAreaFloat > 0.0F) {
                stateInOut.layerBoundWaterMassPerSquareMeter[layerIndex][cellIndex] = layerWaterPerAreaFloat;
                world::accumulate(seededWaterSum, static_cast<double>(layerWaterPerAreaFloat) * cellArea);
                cellHydrated = true;
            }
        }
        if (cellHydrated) {
            ++summary.hydratedCellCount;
        }
    }

    summary.totalSeededWaterMassKilograms = world::combined(seededWaterSum);
    return summary;
}

std::expected<double, std::string> synchronizeSurfaceBoundWaterToThreeDimensionalShell(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, const CrustalSurfaceState& crustalSurface,
    std::span<const thermodynamics::ComponentLaw> laws, world::MaterialFields& fieldsInOut,
    std::vector<thermodynamics::ThermodynamicState>& statesInOut, core::WorkQueue* workQueue) {
    if (!fieldsInOut.grid || fieldsInOut.radialLayerCount == 0U ||
        !hasInitializedLayerBoundWaterStorage(crustalSurface, surfaceGrid.totalCellCount)) {
        return 0.0;
    }
    const auto* waterEquation = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::waterComponent);
    if (waterEquation == nullptr) {
        return std::unexpected("Water equation of state missing from component laws");
    }

    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const double planetRadiusMeters = std::max(crustalSurface.planetRadiusMeters, 1.0);
    const double radiusSquaredSquareMeters = planetRadiusMeters * planetRadiusMeters;
    std::vector<double> cellWaterMasses(cellCount, 0.0);
    bool hasAnyWater = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double waterPerArea = computeCellTotalBoundWaterMassPerSquareMeter(crustalSurface, cellIndex);
        if (waterPerArea > 0.0) {
            cellWaterMasses[cellIndex] =
                waterPerArea * radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            hasAnyWater = true;
        }
    }
    const std::uint32_t columnCount = fieldsInOut.grid->totalCellCount;
    std::vector<double> columnWaterMasses;
    if (hasAnyWater) {
        columnWaterMasses = aggregateSurfaceCellQuantityToMantleColumns(mapping, cellWaterMasses);
        if (columnWaterMasses.size() != columnCount) {
            return 0.0;
        }
    } else {
        columnWaterMasses.assign(columnCount, 0.0);
    }

    const std::array<std::uint32_t, 1U> extraKeys{thermodynamics::waterComponent};
    matter::DenseSpeciesTable table = matter::unpackDenseSpeciesTable(fieldsInOut, extraKeys);
    const std::size_t speciesCount = table.componentKeys.size();
    const std::size_t waterSlot = matter::findSpeciesColumnIndex(table, thermodynamics::waterComponent);
    if (waterSlot >= speciesCount) {
        return std::unexpected("Failed to locate water component column in dense species table");
    }

    const std::uint32_t radialLayerCount = fieldsInOut.radialLayerCount;
    world::CompensatedSum totalNetWaterDeltaSum{};
    bool anyCellModified = false;
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double targetMassKilograms = std::max(columnWaterMasses[columnIndex], 0.0);
        const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
        const std::size_t offset = static_cast<std::size_t>(surfaceCell) * speciesCount;
        const double currentMassKilograms = std::max(table.cellSpeciesMassesKilograms[offset + waterSlot], 0.0);
        const double deltaMassKilograms = targetMassKilograms - currentMassKilograms;
        if (!(std::abs(deltaMassKilograms) > 0.0)) {
            continue;
        }
        table.cellSpeciesMassesKilograms[offset + waterSlot] = targetMassKilograms;
        const double cellPressure =
            surfaceCell < statesInOut.size() ? std::max(statesInOut[surfaceCell].pressurePascals, 0.0) : 0.0;
        const double cellTemperature =
            surfaceCell < statesInOut.size() ? std::max(statesInOut[surfaceCell].temperatureKelvin, 300.0) : 1200.0;
        const auto waterProperties =
            thermodynamics::evaluateMaterialProperties(*waterEquation, cellPressure, cellTemperature);
        fieldsInOut.internalEnergyJoules[surfaceCell] =
            std::max(0.0, fieldsInOut.internalEnergyJoules[surfaceCell] +
                              deltaMassKilograms * waterProperties.specificInternalEnergyJoulesPerKilogram);
        world::accumulate(totalNetWaterDeltaSum, deltaMassKilograms);
        anyCellModified = true;
    }

    if (!anyCellModified) {
        return 0.0;
    }

    if (auto repacked = matter::repackDenseSpeciesTable(table, fieldsInOut, "Surface bound-water 3D synchronization");
        !repacked) {
        return std::unexpected(std::move(repacked.error()));
    }
    auto recovered = thermodynamics::recoverMaterialStates(fieldsInOut, laws, workQueue, statesInOut);
    if (!recovered) {
        return std::unexpected(std::format("Bound-water 3D synchronization EOS recovery failed: {}",
                                           recovered.error().materialError.reason));
    }
    statesInOut = std::move(*recovered);
    return world::combined(totalNetWaterDeltaSum);
}

} // namespace derivean::simulation::crustalSurface
