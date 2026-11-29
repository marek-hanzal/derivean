#pragma once

#include "sphere/type/Impacts.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <vector>

namespace derivean::sim {

// Neukum & Ivanov (1994) / Hartmann (1970) normalized terrestrial impact flux multiplier relative to present (4.6 Gyr).
double planetaryImpactFlux(double planetAgeYears);

// Holsapple (1993), Melosh (1989), Chyba et al. (1993), and Collins et al. (2005) atmospheric entry & crater scaling.
CraterScaling computeImpactScaling(
    double diameterM,
    double velocityKmS,
    double angleDeg,
    ImpactorKind kind,
    double surfaceAirDensityKgM3 = 1.225,
    double targetDensityKgM3 = 2750.0,
    double gravityMs2 = 9.81);

// Advances deterministic deep-time bombardment across [fromYears, toYears], drifting continental craters with
// rigid tectonic blocks, subducting aged oceanic craters, and eroding subaerial crater rims/bowls.
void stepPlanetaryImpacts(SpherePlanet& planet, double fromYears, double toYears);

// Conservatively excavates surviving large basins (R >= 25 km) onto SpherePlanet crustal reservoirs
// (exact zero-sum mass transfer from cavity to ejecta collar) and applies thermal melt-sheet heating.
// Returns true if any new crater was excavated onto the grid.
bool applyCratersToPlanet(SpherePlanet& planet);

// Evaluates continuous analytic crater rim, terraced wall, central peak, peak ring, and ejecta relief on S^2.
ImpactRelief evaluateImpactRelief(const std::vector<ImpactCrater>& craters, Vec3 unitDir, double filterMeters = 0.0, uint64_t seed = 0);

// Deterministic live calendar-time atmospheric bolides, airbursts & ground/ocean impactors (Brown et al. 2002).
std::vector<ImpactEvent> activeImpactEvents(const SpherePlanet& planet, double calendarSeconds);

// Evaluates live bolide optical sky flash and delayed sonic-boom blast overpressure (Collins et al. 2005) at observer.
ImpactLocalEffect impactEffectAt(const std::vector<ImpactEvent>& events, Vec3 observerUnitDir, double calendarSeconds);

// Summarizes preserved planetary craters and live bolides relative to an observer on S^2.
ImpactSummary summarizeImpacts(const SpherePlanet& planet, const std::vector<ImpactEvent>& events, Vec3 unitDir);

} // namespace derivean::sim
