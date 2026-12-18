#include "radial-mechanics/fn/FinalizeHydrostaticFields.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <vector>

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

double computeSphericalShellGravitationalBindingEnergyJoules(const world::MaterialFields& fields) noexcept {
    if (!fields.grid || fields.radialLayerCount == 0U || world::cellCount(fields) == 0U) {
        return 0.0;
    }
    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const double centralMass = world::cellMassKilograms(fields, 0U);
    const double centralRadius = fields.coreInnerRadiusMeters;

    world::CompensatedSum bindingEnergySum{};
    if (centralMass > 0.0 && centralRadius > 0.0) {
        world::accumulate(bindingEnergySum, -0.6 * gravitationalConstant * centralMass * centralMass / centralRadius);
    }

    world::CompensatedSum runningEnclosedMass{};
    world::accumulate(runningEnclosedMass, centralMass);
    for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
        world::CompensatedSum layerMassSum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            world::accumulate(layerMassSum, world::cellMassKilograms(fields, cellIndex));
        }
        const double shellMass = world::combined(layerMassSum);
        const double enclosedBelow = world::combined(runningEnclosedMass);
        const double midpointEnclosedMass = enclosedBelow + 0.5 * shellMass;
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            const double cellMass = world::cellMassKilograms(fields, cellIndex);
            const double midpointRadius =
                0.5 * (fields.innerRadiusMeters[cellIndex] + fields.outerRadiusMeters[cellIndex]);
            if (cellMass > 0.0 && midpointRadius > 0.0) {
                world::accumulate(bindingEnergySum,
                                  -(gravitationalConstant * midpointEnclosedMass * cellMass) / midpointRadius);
            }
        }
        world::accumulate(runningEnclosedMass, shellMass);
    }
    return world::combined(bindingEnergySum);
}

std::expected<HydrostaticRelaxationSummary, std::string> finalizeHydrostaticFields(
    world::MaterialFields& fields, std::span<const double> solvedInternalEnergiesJoules,
    std::span<const double> independentAdiabaticWorkJoules, double mechanicalCompressionWorkJoules,
    double gravitationalBindingEnergyBeforeJoules, std::span<const double> previousSurfaceRadiiMeters,
    double meanSurfaceRadiusBeforeMeters, std::uint32_t iterationCount, std::uint64_t pressureCeilingClampCount,
    std::uint64_t gravityFloorClampCount, std::uint64_t adiabaticEnergyFloorClampCount) {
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

    // Sum independently integrated thermodynamic adiabatic path work (integral T * (dV/dT)_P dP) rather than
    // tautologically subtracting finalEnergy - previousEnergy, so any floor clamp or overwrite is caught downstream.
    world::CompensatedSum adiabaticWorkSum{};
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const double finalEnergy = solvedInternalEnergiesJoules[cellIndex];
        if (!std::isfinite(finalEnergy) || !(finalEnergy > 0.0)) {
            return std::unexpected(
                std::format("Hydrostatic relaxation produced invalid internal energy at cell {}", cellIndex));
        }
        fields.internalEnergyJoules[cellIndex] = finalEnergy;
        world::accumulate(adiabaticWorkSum, independentAdiabaticWorkJoules[cellIndex]);
    }

    const double gravitationalBindingEnergyAfterJoules = computeSphericalShellGravitationalBindingEnergyJoules(fields);
    return HydrostaticRelaxationSummary{
        .pressureVolumeWorkJoules = world::combined(adiabaticWorkSum),
        .mechanicalCompressionWorkJoules = mechanicalCompressionWorkJoules,
        .gravitationalBindingEnergyBeforeJoules = gravitationalBindingEnergyBeforeJoules,
        .gravitationalBindingEnergyAfterJoules = gravitationalBindingEnergyAfterJoules,
        .gravitationalBindingEnergyChangeJoules =
            gravitationalBindingEnergyAfterJoules - gravitationalBindingEnergyBeforeJoules,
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
