#pragma once

#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnMantle::detail {

[[nodiscard]] double computeMantleTemperatureMeanAndAnomaly(const planetColumns::PlanetColumns& columns,
                                                            std::size_t chunkSize, std::size_t chunkCount,
                                                            std::vector<double>& chunkWeightedTemperature,
                                                            std::vector<double>& chunkSolidAngle,
                                                            std::vector<double>& temperatureAnomalyKelvin,
                                                            core::WorkQueue* workQueue);

[[nodiscard]] double computeStokesVelocityFactor(const planetColumns::PlanetColumns& columns,
                                                 double meanMantleTemperatureKelvin,
                                                 double convectionDepthMeters) noexcept;

void evaluatePoloidalMantleVelocityAndTraction(
    planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::span<const double> smoothedPotentialKelvin, double convectionDepthMeters,
    std::vector<core::Vector3Double>* mantleVelocityVectorsOutput, std::vector<double>& chunkMaximumVelocity,
    std::vector<double>& chunkMaximumTraction, ColumnMantleStepSummary* summaryOutput, core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnMantle::detail
