#pragma once

#include "column-atmosphere/schema/ColumnAtmosphereStepSummary.hpp"
#include "column-atmosphere/schema/ImpactAtmosphericErosionResult.hpp"
#include "column-atmosphere/schema/VolcanicAtmosphereForcing.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnAtmosphere {

// Advances planetary volatile reservoirs, magma-ocean exsolution, volcanic outgassing, carbonate-silicate weathering,
// subduction carbonate recycling, H2O & silicate-vapor phase condensation with exact latent heat transfer, XUV/Jeans
// space escape, and sensible thermal coupling with machine-precision constituent mass & energy closure.
// When applySecularWeatheringAndEscape is false (used at Strang thermal midpoints), runs only magma-ocean exsolution,
// phase condensation/evaporation, latent heat closure, and radiative refresh without double-counting secular fluxes.
[[nodiscard]] std::expected<ColumnAtmosphereStepSummary, std::string> evolveColumnAtmosphere(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval,
    const VolcanicAtmosphereForcing& volcanicForcing, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr, bool applySecularWeatheringAndEscape = true);

// Applies exact dt-invariant per-bolide impact atmospheric erosion (Schlichting, Sari & Yalinewich 2015 mass-driven
// tangent-plane plume blowoff) using the projectile's actual radius, optional mass, and available kinetic-energy
// budget, returning exact mechanical escape work and momentum for impact ledger closure while keeping derived
// atmospheric state immediately synchronized.
[[nodiscard]] ImpactAtmosphericErosionResult applyImpactAtmosphericErosion(
    planetColumns::PlanetColumns& columns, double projectileRadiusMeters, double impactSpeedMetersPerSecond,
    double escapeVelocityMetersPerSecond, double availableKineticEnergyJoules,
    double effectiveAtmosphereTemperatureKelvin = -1.0, bool deferRadiativeRefresh = false,
    double projectileMassKilograms = 0.0) noexcept;

} // namespace derivean::simulation::columnAtmosphere
