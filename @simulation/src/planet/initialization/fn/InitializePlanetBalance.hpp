#pragma once

namespace derivean::simulation::material {
struct MaterialProperties;
}

namespace derivean::simulation::planet {

struct PlanetConfiguration;
struct PlanetState;

void initializePlanetBalance(
    PlanetState& state,
    const PlanetConfiguration& configuration,
    const material::MaterialProperties& materialProperties,
    double totalSurfaceAreaSquareMeters,
    double totalVolumeCubicMeters,
    double totalDepthTemperatureVolume,
    double initialRadiatedPowerWatts,
    double initialGeothermalPowerWatts
) noexcept;

} // namespace derivean::simulation::planet
