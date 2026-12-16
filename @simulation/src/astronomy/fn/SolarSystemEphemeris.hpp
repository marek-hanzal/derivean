#pragma once

#include "astronomy/fn/NiceModelMigrationEphemeris.hpp"
#include "astronomy/fn/OrbitalGeometryMath.hpp"
#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "astronomy/schema/SolarSystemEphemerisState.hpp"
#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::astronomy {

// Evaluates Keplerian heliocentric and planet-fixed geocentric positions, Mallama & Hilton (2018)
// visual magnitudes, ecliptic pole orientation, and periodic Great Comet geometry for all 7 major
// Solar System planets across 0..4.568+ Gyr in 106-bit double-word phase arithmetic.
[[nodiscard]] SolarSystemEphemerisState evaluateSolarSystemEphemeris(
    const PlanetaryOrbitConfiguration& configuration, const time::SimulationClock& elapsedSimulationClock,
    const PlanetaryAstronomyState& planet) noexcept;

} // namespace derivean::simulation::astronomy
