#pragma once

#include "impacts/type/ImpactContext.hpp"
#include "impacts/type/ImpactShock.hpp"
#include "impacts/type/Impacts.hpp"

#include <span>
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

ImpactEnvironment impactEnvironment(const ImpactView& view, size_t cell);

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
// Advances retained scars along substepped crustal trajectories (<= 0.05 Myr internal cadence with
// Voronoi boundary-crossing bisection for batch-invariant freshness on moving heterogeneous terrain)
// and resolves impacts arriving in (fromYears, toYears]. Appends major impact shocks to `outShocks`
// when provided. Returns whether any arrival excavated the committed surface.
bool stepPlanetaryImpacts(ImpactContext& ctx, double fromYears, double toYears, core::Workers* workers = nullptr,
                          std::vector<ImpactShock>* outShocks = nullptr);

// Conservatively excavates large fresh basins on the IcoGrid (moving felsic/basalt mass from cavity
// to sediment/ejecta collar with exact zero net mass change).
bool applyCratersToPlanet(ImpactContext& ctx);

// Conservative active relief footprint and positive/negative vertical amplitude bounds for one crater.
CraterReliefBounds craterReliefBounds(const ImpactCrater& crater);

// Evaluates continuous analytic crater relief (simple bowl, complex terraced wall, central peak, peak ring,
// oblique elliptical cavity/uprange gouge, butterfly ejecta blanket, melt sheet, arrested meteorite core,
// and Carslaw & Jaeger 1959 cooling surface heat anomaly) with Nyquist anti-aliasing.
// Optional `craterScales` (same size as `craters`) applies a spatially constant per-crater amplitude scale
// to both offset and gradient so zero-net-volume and exact slope invariants hold under water-ledger guards.
ImpactRelief evaluateImpactRelief(const std::vector<ImpactCrater>& craters, geometry::Vec3 unitDir,
                                  double filterMeters, double planetAgeYears = -1.0,
                                  std::span<const double> craterScales = {});

// Summarizes crater preservation and live bolide telemetry at `unitDir` for Field Inspector.
ImpactSummary summarizeImpacts(const ImpactView& view, const std::vector<ImpactEvent>& events, geometry::Vec3 unitDir);

} // namespace derivean::impacts
