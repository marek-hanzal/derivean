#include "planet/initialization/fn/InitializePlanetCellInterior.hpp"

#include "interior/geothermal/fn/ComputeGeothermalProperties.hpp"
#include "interior/lithosphere/fn/ComputeLithosphereProperties.hpp"
#include "interior/type/PlanetInteriorConfiguration.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/initialization/type/InitialMantleTemperatureDeltas.hpp"
#include "planet/type/PlanetState.hpp"

#include <algorithm>

namespace derivean::simulation::planet {

double initializePlanetCellInterior(
    PlanetState& state,
    std::uint32_t cellIndex,
    const interior::PlanetInteriorConfiguration& configuration,
    const InitialMantleTemperatureDeltas& temperatureDeltas,
    const material::PhaseEquilibriumState& surfaceEquilibrium,
    bool isMoltenSilicateRegime
) noexcept {
    const double cellMantleDeltaKelvin = temperatureDeltas.upperKelvin[cellIndex];
    const double cellMantleTemperatureKelvin = std::max(
        configuration.initialMantlePotentialTemperatureKelvin + cellMantleDeltaKelvin,
        configuration.minimumMantleTemperatureKelvin
    );
    const double initialCrustMeters = interior::resolveInitialCrustThicknessMeters(
        configuration,
        cellMantleTemperatureKelvin,
        surfaceEquilibrium.temperatureKelvin,
        surfaceEquilibrium.solidFraction,
        isMoltenSilicateRegime
    );
    const double initialGeothermalFlux = interior::computeInstantaneousGeothermalFluxWattsPerSquareMeter(
        configuration,
        cellMantleTemperatureKelvin,
        surfaceEquilibrium.temperatureKelvin,
        initialCrustMeters
    );
    state.mantleTemperatureDeltaKelvin[cellIndex] = cellMantleDeltaKelvin;
    state.lowerMantleTemperatureDeltaKelvin[cellIndex] = temperatureDeltas.lowerKelvin[cellIndex];
    state.broadUpperMantleDeltaKelvin[cellIndex] = temperatureDeltas.broadUpperKelvin[cellIndex];
    state.crustThicknessMeters[cellIndex] = initialCrustMeters;
    state.basalGeothermalFluxWattsPerSquareMeter[cellIndex] = initialGeothermalFlux;
    state.lithosphereThicknessMeters[cellIndex] = interior::computeMechanicalLithosphereThicknessMeters(
        configuration,
        initialCrustMeters,
        0.0,
        surfaceEquilibrium.temperatureKelvin,
        cellMantleTemperatureKelvin
    );
    state.crustBulkDensityKilogramsPerCubicMeter[cellIndex] =
        interior::computeCrustBulkDensityKilogramsPerCubicMeter(configuration, 0.0);
    state.asthenosphereLog10ViscosityPascalSeconds[cellIndex] =
        interior::computeAsthenosphereLog10ViscosityPascalSeconds(configuration, cellMantleTemperatureKelvin);
    state.isostaticElevationMeters[cellIndex] = interior::computeIsostaticElevationMeters(
        configuration,
        0.0,
        0.0,
        state.lithosphereThicknessMeters[cellIndex],
        surfaceEquilibrium.temperatureKelvin,
        cellMantleTemperatureKelvin
    );
    return initialGeothermalFlux;
}

} // namespace derivean::simulation::planet
