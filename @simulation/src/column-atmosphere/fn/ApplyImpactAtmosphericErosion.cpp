#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"

#include "column-atmosphere/fn/ColumnAtmosphereEscape.hpp"

namespace derivean::simulation::columnAtmosphere {

ImpactAtmosphericErosionResult applyImpactAtmosphericErosion(
    planetColumns::PlanetColumns& columns, double projectileRadiusMeters, double impactSpeedMetersPerSecond,
    double escapeVelocityMetersPerSecond, double availableKineticEnergyJoules,
    double effectiveAtmosphereTemperatureKelvin, bool deferRadiativeRefresh, double projectileMassKilograms) noexcept {
    return applyImpactAtmosphericErosionKernel(columns, projectileRadiusMeters, impactSpeedMetersPerSecond,
                                               escapeVelocityMetersPerSecond, availableKineticEnergyJoules,
                                               effectiveAtmosphereTemperatureKelvin, deferRadiativeRefresh,
                                               projectileMassKilograms);
}

} // namespace derivean::simulation::columnAtmosphere
