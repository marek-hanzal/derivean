#pragma once

#include "sphere/type/Impacts.hpp"
#include "sphere/type/SpectralAir.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <vector>

namespace derivean::sim {

// Returns deterministic active live bolides, airbursts, and surface/ocean impactors at `calendarSeconds`
// following Brown et al. (2002) size-frequency power law scaled by planetary epoch flux.
std::vector<ImpactEvent> activeImpactEvents(const SpherePlanet& planet, double calendarSeconds);

// Returns every deterministic live impact event whose active window [startSeconds, startSeconds + durationSec]
// overlaps [fromSeconds, toSeconds], so coarse integration cadences never drop short-lived events.
std::vector<ImpactEvent> impactEventsInWindow(const SpherePlanet& planet,
                                              double fromSeconds, double toSeconds);

// Injects fine wind-transported impact ejecta/condensate aerosol (Toon et al. 1997) from active surface
// and low-altitude impacts into `air.dust`, where SpectralAir advects it downwind and applies Beer-Lambert cooling.
void injectImpactEjectaDust(SpectralAir& air, const SpherePlanet& planet,
                            const std::vector<ImpactEvent>& events, double dt);

// Integrates ejecta dust across [fromSeconds, fromSeconds + dt] using each overlapping event's exact
// overlap duration min(fromSeconds + dt, ev.end) - max(fromSeconds, ev.start), conserving total
// injected dust mass and dropping zero events across any atmosphere integration cadence.
void injectImpactEjectaDustForWindow(SpectralAir& air, const SpherePlanet& planet,
                                     double fromSeconds, double dt);

// Evaluates local optical flash, Collins et al. (2005) fireball thermal pulse & cooling heat anomaly,
// downwind advected local dust plume (using ECEF wind vector `localWindEcef` projected onto S^2 tangent),
// and delayed acoustic shockwave at the given direction and altitude.
ImpactLocalEffect impactEffectAt(const std::vector<ImpactEvent>& events, geometry::Vec3 observerUnitDir,
                                 double calendarSeconds, geometry::Vec3 localWindEcef = {}, double observerAltitudeM = 0.0);

} // namespace derivean::sim
