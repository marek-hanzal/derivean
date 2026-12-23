#pragma once

#include "column-hydrosphere/schema/ColumnSeaIceSample.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>

namespace derivean::simulation::columnHydrosphere::detail {

[[nodiscard]] ColumnSeaIceSample evaluateColumnSeaIceAtTemperature(double waterMassKilograms,
                                                                   double cellAreaSquareMeters, bool molten,
                                                                   double surfaceTemperatureKelvin,
                                                                   double basalHeatFluxWattsPerSquareMeter,
                                                                   double temperateOceanCirculation) noexcept;

[[nodiscard]] double solveCoupledSeaIceFusionEnergyIntoCrust(const planetColumns::PlanetColumns& columns,
                                                             double previousTotalSurfaceIceMassKilograms,
                                                             std::size_t chunkSize, std::size_t chunkCount,
                                                             core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnHydrosphere::detail
