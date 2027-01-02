#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/schema/ColumnSeaIceSample.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere::detail {

[[nodiscard]] ColumnSeaIceSample evaluateColumnSeaIceAtTemperature(
    double waterMassKilograms, double cellAreaSquareMeters, bool molten, double surfaceTemperatureKelvin,
    double basalHeatFluxWattsPerSquareMeter, double temperateOceanCirculation,
    double oceanBasalHeatFluxWattsPerSquareMeter = temperatePolarOceanHeatFluxWattsPerSquareMeter) noexcept;

[[nodiscard]] ColumnSeaIceSample evaluateColumnSeaIceOverDuration(
    double waterMassKilograms, double cellAreaSquareMeters, bool molten, double surfaceTemperatureKelvin,
    double basalHeatFluxWattsPerSquareMeter, double temperateOceanCirculation,
    double oceanBasalHeatFluxWattsPerSquareMeter, double priorIceMassKilograms, double priorIceFraction,
    double durationSeconds) noexcept;

struct LocalSeaIceFusionSolution {
    double convergedOceanCirculation = 1.0;
    std::vector<double> energyIntoColumnJoules;
};

[[nodiscard]] LocalSeaIceFusionSolution solveLocalCoupledSeaIceFusionEnergy(
    const planetColumns::PlanetColumns& columns, std::size_t chunkSize, std::size_t chunkCount,
    core::WorkQueue* workQueue, std::span<const double> oceanBasalHeatFluxWattsPerSquareMeter = {},
    double durationSeconds = -1.0);

} // namespace derivean::simulation::columnHydrosphere::detail
