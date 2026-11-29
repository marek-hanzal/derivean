#pragma once

#include "sphere/type/Impacts.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <vector>

namespace derivean::sim {

// Relative planetary bombardment flux normalized to 1.0 at present-day Earth (4.6 Gyr).
// Follows Neukum & Ivanov (1994) exponential early accretion decay + Late Heavy Bombardment pulse (~0.65 Gyr).
double planetaryImpactFlux(double planetAgeYears);

// Computes atmospheric entry, aerodynamic pancake airburst (Chyba et al. 1993), Holsapple (1993) / Melosh (1989)
// crater scaling, Schultz & Gault (1990) / Elbeshausen et al. (2013) oblique ellipticity, Poncelet (1839)
// stopping/penetration & Pierazzo & Melosh (2000) surviving mass, Collins et al. (2005) fireball thermal energy,
// and Toon et al. (1997) ejecta aerosol dust mass.
CraterScaling computeImpactScaling(
    double diameterM,
    double velocityKmS,
    double angleDeg,
    ImpactorKind kind,
    double surfaceAirDensityKgM3 = 1.225,
    double targetDensityKgM3 = 2700.0,
    double gravityMs2 = 9.81);

// Advances deep-time planetary cratering across (fromYears, toYears], tracking continental drift,
// magma-ocean relaxation, oceanic subduction, and fluvial erosion.
void stepPlanetaryImpacts(SpherePlanet& planet, double fromYears, double toYears);

// Conservatively excavates large fresh basins on the IcoGrid (moving felsic/basalt mass from cavity
// to sediment/ejecta collar with exact zero net mass change) and imparts shock heat to mantleTemp.
bool applyCratersToPlanet(SpherePlanet& planet);

// Evaluates continuous analytic crater relief (simple bowl, complex terraced wall, central peak, peak ring,
// oblique elliptical cavity/uprange gouge, butterfly ejecta blanket, melt sheet, arrested meteorite core,
// and Carslaw & Jaeger 1959 cooling surface heat anomaly) with Nyquist anti-aliasing.
ImpactRelief evaluateImpactRelief(const std::vector<ImpactCrater>& craters, Vec3 unitDir,
                                  double filterMeters, uint64_t seed, double planetAgeYears = -1.0);

// Summarizes crater preservation and live bolide telemetry at `unitDir` for Field Inspector.
ImpactSummary summarizeImpacts(const SpherePlanet& planet, const std::vector<ImpactEvent>& events, Vec3 unitDir);

} // namespace derivean::sim
