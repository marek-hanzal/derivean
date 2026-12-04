#pragma once

#include "impacts/type/ImpactShock.hpp"
#include "impacts/type/Impacts.hpp"
#include "planet/type/Planet.hpp"

#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::impacts {

// Relative planetary bombardment flux normalized to 1.0 at present-day Earth (4.6 Gyr).
// Follows Neukum & Ivanov (1994) exponential early accretion decay + Late Heavy Bombardment pulse (~0.65 Gyr).
double planetaryImpactFlux(double planetAgeYears);

struct ImpactEnvironment {
    double airDensityKgM3{1.225};
    double scaleHeightM{8000.0};
    double rockDensityKgM3{2700.0};
    double gravityMs2{9.81};
    double waterDepthM{};
};

ImpactEnvironment impactEnvironment(const planet::Planet& planet, size_t cell);

// Computes atmospheric entry, aerodynamic pancake airburst (Chyba et al. 1993), Holsapple (1993) / Melosh (1989)
// crater scaling, Schultz & Gault (1990) / Elbeshausen et al. (2013) oblique ellipticity, Poncelet (1839)
// stopping/penetration & Pierazzo & Melosh (2000) surviving mass, Collins et al. (2005) fireball thermal energy,
// and Toon et al. (1997) ejecta aerosol dust mass.
CraterScaling computeImpactScaling(
    double diameterM,
    double velocityKmS,
    double angleDeg,
    ImpactorKind kind,
    ImpactEnvironment environment = {});

std::vector<PrimordialImpactor> seedPrimordialImpactors(uint64_t seed);
// Advances retained scars and resolves the impacts arriving in (fromYears, toYears].
// Appends major impact shocks to `outShocks` when provided. Returns whether any arrival excavated the committed surface.
bool stepPlanetaryImpacts(planet::Planet& planet, double fromYears, double toYears, core::Workers* workers = nullptr,
                          std::vector<ImpactShock>* outShocks = nullptr);

// Conservatively excavates large fresh basins on the IcoGrid (moving felsic/basalt mass from cavity
// to sediment/ejecta collar with exact zero net mass change).
bool applyCratersToPlanet(planet::Planet& planet);

// Evaluates continuous analytic crater relief (simple bowl, complex terraced wall, central peak, peak ring,
// oblique elliptical cavity/uprange gouge, butterfly ejecta blanket, melt sheet, arrested meteorite core,
// and Carslaw & Jaeger 1959 cooling surface heat anomaly) with Nyquist anti-aliasing.
ImpactRelief evaluateImpactRelief(const std::vector<ImpactCrater>& craters, geometry::Vec3 unitDir,
                                  double filterMeters, double planetAgeYears = -1.0);

// Summarizes crater preservation and live bolide telemetry at `unitDir` for Field Inspector.
ImpactSummary summarizeImpacts(const planet::Planet& planet, const std::vector<ImpactEvent>& events, geometry::Vec3 unitDir);

} // namespace derivean::impacts
