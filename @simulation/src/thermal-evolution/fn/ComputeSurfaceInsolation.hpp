#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "solar-orbit/schema/SolarOrbitElements.hpp"
#include "thermal-evolution/schema/CellThermalProperties.hpp"

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::thermalEvolution {

// Diurnal-mean cosine of solar zenith angle at latitude and solar declination (Milankovitch 1941;
// Berger 1978; Hartmann 2016 Ch. 2). See docs/credits.md#planetary-thermal-evolution-v6.
[[nodiscard]] double computeDailyMeanZenithCosine(double latitudeRadians, double solarDeclinationRadians) noexcept;

// Exact orbital time-averaged top-of-surface solar flux F_solar(latitude) [W/m^2] around an eccentric,
// oblique Kepler orbit (using Kepler's second law exact distance cancellation 1 / sqrt(1 - e^2) and
// 16-point Gauss-Legendre quadrature split at the polar circle boundary).
[[nodiscard]] double computeOrbitAveragedInsolationFluxWattsPerSquareMeter(
    double latitudeRadians, double referenceSolarIrradianceWattsPerSquareMeter,
    const astronomy::SolarOrbitElements& orbitElements) noexcept;

// Per-cell absorbed solar power [W] (nonzero only on outermost surface cells) evaluated at the midpoint
// of interval: uses orbit-averaged insolation when duration > solarDaySeconds (Deep Time regime) and
// exact polygon sunlit solid-angle projection when duration <= solarDaySeconds (Day Time regime).
[[nodiscard]] std::expected<std::vector<double>, std::string> computeSurfaceAbsorbedSolarPowersWatts(
    const world::MaterialFields& fields, std::span<const CellThermalProperties> cellProperties,
    const time::PhysicalInterval& interval, const astronomy::PlanetaryOrbitConfiguration& orbitConfiguration);

} // namespace derivean::simulation::thermalEvolution
