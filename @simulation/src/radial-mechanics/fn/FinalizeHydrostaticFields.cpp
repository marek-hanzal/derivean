#include "radial-mechanics/fn/FinalizeHydrostaticFields.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "radial-mechanics/fn/SolveCellAdiabaticVolume.hpp"

#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::radialMechanics {

double computeSolidAngleWeightedMeanRadius(std::span<const double> surfaceRadiiMeters,
                                           std::span<const double> solidAnglesSteradians) noexcept {
    world::CompensatedSum weightedSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::size_t index = 0U; index < surfaceRadiiMeters.size(); ++index) {
        world::accumulate(weightedSum, surfaceRadiiMeters[index] * solidAnglesSteradians[index]);
        world::accumulate(solidAngleSum, solidAnglesSteradians[index]);
    }
    const double totalSolidAngle = world::combined(solidAngleSum);
    return totalSolidAngle > 0.0 ? (world::combined(weightedSum) / totalSolidAngle) : 0.0;
}

std::expected<HydrostaticRelaxationSummary, std::string> finalizeHydrostaticFields(
    world::MaterialFields& fields, std::span<const double> previousVolumesCubicMeters,
    std::span<const double> previousPressuresPascals, std::span<const double> previousInternalEnergiesJoules,
    std::span<const double> previousSurfaceRadiiMeters, std::span<const double> targetPressuresPascals,
    double meanSurfaceRadiusBeforeMeters, std::uint32_t iterationCount, std::uint64_t pressureCeilingClampCount,
    std::uint64_t gravityFloorClampCount) {
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::size_t totalCells = world::cellCount(fields);

    fields.centroidMeters[0] = {0.0, 0.0, 0.0};
    double maximumSurfaceDisplacement = 0.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const auto& direction = grid.cellDirections[columnIndex];
        for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
            const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            const double centroidRadius = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[cellIndex],
                                                                                fields.outerRadiusMeters[cellIndex]);
            fields.centroidMeters[cellIndex] = core::scaleVector(direction, centroidRadius);
        }
        const std::size_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
        const double newSurfaceRadius = fields.outerRadiusMeters[surfaceCell];
        fields.surfaceRadiusMeters[columnIndex] = newSurfaceRadius;
        maximumSurfaceDisplacement =
            std::max(maximumSurfaceDisplacement, std::abs(newSurfaceRadius - previousSurfaceRadiiMeters[columnIndex]));
    }

    world::CompensatedSum pressureVolumeWorkSum{};
    std::uint64_t adiabaticEnergyFloorClampCount = 0U;
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        bool energyFloorApplied = false;
        const double finalEnergy = computeRealizedAdiabaticInternalEnergy(
            previousVolumesCubicMeters[cellIndex], previousPressuresPascals[cellIndex],
            previousInternalEnergiesJoules[cellIndex], targetPressuresPascals[cellIndex],
            fields.volumeCubicMeters[cellIndex], &energyFloorApplied);
        if (energyFloorApplied) {
            ++adiabaticEnergyFloorClampCount;
        }
        if (!std::isfinite(finalEnergy) || !(finalEnergy > 0.0)) {
            return std::unexpected(
                std::format("Hydrostatic relaxation produced invalid internal energy at cell {}", cellIndex));
        }
        fields.internalEnergyJoules[cellIndex] = finalEnergy;
        world::accumulate(pressureVolumeWorkSum, finalEnergy - previousInternalEnergiesJoules[cellIndex]);
    }

    return HydrostaticRelaxationSummary{
        .pressureVolumeWorkJoules = world::combined(pressureVolumeWorkSum),
        .meanSurfaceRadiusBeforeMeters = meanSurfaceRadiusBeforeMeters,
        .meanSurfaceRadiusAfterMeters =
            computeSolidAngleWeightedMeanRadius(fields.surfaceRadiusMeters, grid.cellSolidAnglesSteradians),
        .maximumSurfaceDisplacementMeters = maximumSurfaceDisplacement,
        .iterationCount = iterationCount,
        .pressureCeilingClampCount = pressureCeilingClampCount,
        .gravityFloorClampCount = gravityFloorClampCount,
        .adiabaticEnergyFloorClampCount = adiabaticEnergyFloorClampCount,
    };
}

} // namespace derivean::simulation::radialMechanics
