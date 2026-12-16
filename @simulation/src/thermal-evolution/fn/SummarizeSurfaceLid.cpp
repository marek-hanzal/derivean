#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::thermalEvolution {

SurfaceLidObservableSummary summarizeSurfaceLidObservables(const world::MaterialFields& fields,
                                                           std::span<const thermodynamics::ThermodynamicState> states,
                                                           const SurfaceLidModel& model,
                                                           std::span<const double> solarPowersWatts,
                                                           double spaceTemperatureFourth) noexcept {
    if (!fields.grid || fields.radialLayerCount == 0U) {
        return {};
    }
    const auto& grid = *fields.grid;
    world::CompensatedSum solidAngleSum{};
    world::CompensatedSum weightedSkinSum{};
    world::CompensatedSum equatorSolidAngleSum{};
    world::CompensatedSum equatorSkinSum{};
    world::CompensatedSum poleSolidAngleSum{};
    world::CompensatedSum poleSkinSum{};
    world::CompensatedSum surfaceAreaSum{};
    world::CompensatedSum conductivePowerSum{};

    for (std::uint32_t columnIndex = 0U; columnIndex < grid.totalCellCount; ++columnIndex) {
        const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, fields.radialLayerCount);
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        const double surfaceArea = world::radialFaceAreaSquareMeters(solidAngle, fields.outerRadiusMeters[surfaceCell]);
        const auto& state = states[surfaceCell];
        double totalMass = 0.0;
        double liquidMass = 0.0;
        for (const auto& phase : state.components) {
            totalMass += phase.solidMassKilograms + phase.liquidMassKilograms;
            liquidMass += phase.liquidMassKilograms;
        }
        const double liquidFraction = totalMass > 0.0 ? std::clamp(liquidMass / totalMass, 0.0, 1.0) : 0.0;
        const auto balance = evaluateSurfaceLidBalance(model, surfaceCell, state.temperatureKelvin, liquidFraction, 0.0,
                                                       solarPowersWatts[surfaceCell], spaceTemperatureFourth);
        const double latitude = std::asin(std::clamp(grid.cellDirections[columnIndex].coordinateY, -1.0, 1.0));
        world::accumulate(solidAngleSum, solidAngle);
        world::accumulate(weightedSkinSum, solidAngle * balance.skinTemperatureKelvin);
        if (std::abs(latitude) < 0.25) {
            world::accumulate(equatorSolidAngleSum, solidAngle);
            world::accumulate(equatorSkinSum, solidAngle * balance.skinTemperatureKelvin);
        } else if (std::abs(latitude) > 1.2) {
            world::accumulate(poleSolidAngleSum, solidAngle);
            world::accumulate(poleSkinSum, solidAngle * balance.skinTemperatureKelvin);
        }
        world::accumulate(surfaceAreaSum, surfaceArea);
        world::accumulate(conductivePowerSum, balance.effectiveLidConductanceWattsPerKelvin *
                                                  (state.temperatureKelvin - balance.skinTemperatureKelvin));
    }

    const double totalSolidAngle = world::combined(solidAngleSum);
    const double equatorSolidAngle = world::combined(equatorSolidAngleSum);
    const double poleSolidAngle = world::combined(poleSolidAngleSum);
    const double totalArea = world::combined(surfaceAreaSum);
    return SurfaceLidObservableSummary{
        .meanSkinTemperatureKelvin = totalSolidAngle > 0.0 ? (world::combined(weightedSkinSum) / totalSolidAngle) : 0.0,
        .equatorSkinTemperatureKelvin =
            equatorSolidAngle > 0.0 ? (world::combined(equatorSkinSum) / equatorSolidAngle) : 0.0,
        .poleSkinTemperatureKelvin = poleSolidAngle > 0.0 ? (world::combined(poleSkinSum) / poleSolidAngle) : 0.0,
        .meanConductiveHeatFluxWattsPerSquareMeter =
            totalArea > 0.0 ? (world::combined(conductivePowerSum) / totalArea) : 0.0,
    };
}

} // namespace derivean::simulation::thermalEvolution
