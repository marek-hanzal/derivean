#pragma once

#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/PlateEdgeCrustForcing.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <span>

namespace derivean::simulation::tectonicPlates {

[[nodiscard]] TectonicPlatePlanetState initializeTectonicPlatePlanetState(const sphere::VoronoiSphereGrid& grid);

[[nodiscard]] bool advanceTectonicPlatePlanetState(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    double meanMantlePotentialTemperatureKelvin, double surfaceGravityMetersPerSecondSquared, bool isMagmaOceanLockedUp,
    bool enableTectonicPlates, double stepDeltaSeconds, double elapsedAgeYears, TectonicPlatePlanetState& plateState,
    std::span<const PlateEdgeCrustForcing> edgeCrustForcings = {},
    std::span<const double> cellGravitationalPotentialsNewtonsPerMeter = {});

} // namespace derivean::simulation::tectonicPlates
