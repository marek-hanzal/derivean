#pragma once

#include "sphere/type/Impacts.hpp"
#include "sphere/type/SpectralAir.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <vector>

namespace derivean::sim {

// Returns deterministic active live bolides, airbursts, and surface/ocean impactors at `calendarSeconds`
// following Brown et al. (2002) size-frequency power law scaled by planetary epoch flux.
std::vector<ImpactEvent> activeImpactEvents(const SpherePlanet& planet, double calendarSeconds);

// Injects fine wind-transported impact ejecta/condensate aerosol (Toon et al. 1997) from active surface
// and low-altitude impacts into `air.dust`, where SpectralAir advects it downwind and applies Beer-Lambert cooling.
void injectImpactEjectaDust(SpectralAir& air, const SpherePlanet& planet,
                            const std::vector<ImpactEvent>& events, double dt);

// Evaluates local optical flash, Collins et al. (2005) fireball thermal pulse & cooling heat anomaly,
// downwind advected local dust plume (using ECEF wind vector `localWindEcef` projected onto S^2 tangent),
// and delayed acoustic shockwave at the given direction and altitude.
ImpactLocalEffect impactEffectAt(const std::vector<ImpactEvent>& events, Vec3 observerUnitDir,
                                 double calendarSeconds, Vec3 localWindEcef = {}, double observerAltitudeM = 0.0);

} // namespace derivean::sim
