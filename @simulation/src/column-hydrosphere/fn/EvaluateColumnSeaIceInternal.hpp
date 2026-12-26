#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/schema/ColumnSeaIceSample.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <span>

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

[[nodiscard]] double solveCoupledSeaIceFusionEnergyIntoCrust(
    const planetColumns::PlanetColumns& columns, double previousTotalSurfaceIceMassKilograms, std::size_t chunkSize,
    std::size_t chunkCount, core::WorkQueue* workQueue,
    std::span<const double> oceanBasalHeatFluxWattsPerSquareMeter = {}, double durationSeconds = -1.0);

} // namespace derivean::simulation::columnHydrosphere::detail
