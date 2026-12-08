#pragma once

#include <cstdint>

namespace derivean::simulation::interior {
struct PlanetInteriorConfiguration;
}

namespace derivean::simulation::material {
struct PhaseEquilibriumState;
}

namespace derivean::simulation::planet {

struct InitialMantleTemperatureDeltas;
struct PlanetState;

// Populates the initial crust and interior columns and returns the initial geothermal power density.
double initializePlanetCellInterior(
    PlanetState& state,
    std::uint32_t cellIndex,
    const interior::PlanetInteriorConfiguration& configuration,
    const InitialMantleTemperatureDeltas& temperatureDeltas,
    const material::PhaseEquilibriumState& surfaceEquilibrium,
    bool isMoltenSilicateRegime
) noexcept;

} // namespace derivean::simulation::planet
