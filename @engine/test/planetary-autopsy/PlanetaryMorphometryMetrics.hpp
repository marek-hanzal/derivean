#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planetary-autopsy/PlanetaryAutopsyTypes.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::test::planetaryAutopsy {

[[nodiscard]] double resolveAutopsyReferenceSeaLevelMeters(
    const surfaceExplorer::PlanetarySurfaceRelief& relief) noexcept;

[[nodiscard]] HypsometricBimodalityMetrics computeHypsometricBimodalityMetrics(
    const simulation::planetColumns::PlanetColumns& columns, const surfaceExplorer::PlanetarySurfaceRelief& relief);

[[nodiscard]] ContinentCoastlineMetrics computeContinentCoastlineMetrics(
    const simulation::planetColumns::PlanetColumns& columns, const surfaceExplorer::PlanetarySurfaceRelief& relief);

[[nodiscard]] OrogenicRidgeCoherenceMetrics computeOrogenicRidgeCoherenceMetrics(
    const simulation::planetColumns::PlanetColumns& columns, const surfaceExplorer::PlanetarySurfaceRelief& relief);

namespace detail {

void populateActiveMarginsAndCoastlineFractal(const simulation::planetColumns::PlanetColumns& columns,
                                              const surfaceExplorer::PlanetarySurfaceRelief& relief,
                                              const std::vector<std::uint8_t>& isDryLand,
                                              const std::vector<std::uint8_t>& isMajorContinentCell,
                                              ContinentCoastlineMetrics& metricsInOut);

} // namespace detail

} // namespace derivean::engine::test::planetaryAutopsy
