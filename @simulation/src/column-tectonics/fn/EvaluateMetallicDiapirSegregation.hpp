#pragma once

#include "column-tectonics/schema/MetallicDiapirSegregationSummary.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnTectonics {

// Evaluates the gravity- and strength-scaled critical crustal support thickness [m] below which thin dispersed or
// oxidized surface metallic iron remains mechanically supported by intact rock cohesion (Golabek et al. 2009;
// Byerlee 1978; Turcotte & Schubert 2014). Vanishes smoothly to 0 m on molten crust and weakens on fractured rock.
[[nodiscard]] double computeCriticalSupportedSurfaceIronThicknessMeters(double surfaceGravityMetersPerSecondSquared,
                                                                        double surfaceLiquidFraction,
                                                                        double brittleDamage) noexcept;

// Evaluates the exact semigroup-invariant Rayleigh-Taylor / Stokes diapiric foundering thickness [m] removed from
// excess dense crustal metallic iron over durationSeconds (Monteux et al. 2009; Golabek et al. 2009; Rubie et al.
// 2003; Turcotte & Schubert 2014 Ch. 6). Integrates dh_ex/dt = -C_RT * (Delta rho * g / eta_eff) * h_ex^2 in closed
// form so 1 x dt == N x (dt / N) identically with unconditional positivity and C^1 onset above h_crit.
[[nodiscard]] double computeColumnMetallicDiapirSegregationThicknessMeters(
    double surfaceIronThicknessMeters, double surfaceGravityMetersPerSecondSquared, double mantleTemperatureKelvin,
    double surfaceLiquidFraction, double brittleDamage, double durationSeconds) noexcept;

// Deterministically founders excess thick crustal metallic iron from authoritative ColumnStratigraphy (bottom-up,
// preserving thin surficial veneers) into PlanetCoreReservoir with exact mass, 106-bit energy, and 1T == NT parity.
[[nodiscard]] MetallicDiapirSegregationSummary evolveColumnMetallicDiapirSegregation(
    planetColumns::PlanetColumns& columns, double durationSeconds, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnTectonics
