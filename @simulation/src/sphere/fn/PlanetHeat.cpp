// Coupled core, mantle and surface energy solve (858 lines). Core cooling,
// inner-core crystallization, crustal/mantle radiogenics, Costa suspension
// rheology, Solomatov stagnant-lid transition, physical SW+cloud radiation, and
// Hunten/XUV H escape with stoichiometric O₂ share one conserved solver.
#include "sphere/fn/PlanetHeat.hpp"

#include "astronomy/constant/DeepTime.hpp"
#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/ApproxErf.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/RootFind.hpp"
#include "geometry/constant/Sphere.hpp"
#include "hydrology/constant/Water.hpp"
#include "sphere/constant/Mantle.hpp"
#include "sphere/fn/CarbonChemistry.hpp"
#include "sphere/fn/CoreHeat.hpp"
#include "sphere/fn/LidConductance.hpp"
#include "sphere/fn/MantleWater.hpp"
#include "sphere/fn/PlanetCarbon.hpp"
#include "sphere/fn/PlanetClouds.hpp"
#include "sphere/fn/PlanetRadiation.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/WaterPhase.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::sim {
namespace {

constexpr double Area = 4.0 * std::numbers::pi * PlanetRadius * PlanetRadius;
constexpr double Diffusivity = SilicateConductivity / (SilicateDensity * SilicateHeatCapacity);
constexpr double Bar = 1e5;
constexpr double WaterToColumnMass = LiquidEquivalentDensity / Area;
constexpr double TripleKelvin = 273.16;
constexpr double IceFusionJkg = 333'550.0;
constexpr double IceHeatCapacity = 2100.0;    // J/(kg K)
constexpr double VaporHeatCapacity = 2000.0;  // J/(kg K)
constexpr double DryHeatCapacity = 1000.0;    // J/(kg K), N₂/CO₂/O₂ sensible heat

double smooth01(double x) {
    const double t = std::clamp(x, 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

struct MantleBin {
    double mass; // kg per m² of outer surface
    double adiabat;
    double solidus; // reduced to zero-pressure potential temperature
    double liquidus;
};

const auto MantleBins = [] {
    std::array<MantleBin, 24> bins;
    const double dz = MantleShellDepthM / bins.size();
    for (size_t i = 0; i < bins.size(); ++i) {
        const double x = double(i) * dz;
        const double z = x + 0.5 * dz;
        const double outer = 1.0 - x / PlanetRadius;
        const double inner = 1.0 - (x + dz) / PlanetRadius;
        // PREM depth-averaged mantle density (Dziewonski & Anderson 1981, credits/planet.md):
        // upper mantle ~3380 kg/m³, transition zone (410-660 km) ~3850 kg/m³, lower mantle
        // (660-2900 km) compressing linearly from 4380 to 5560 kg/m³ (~4.01e24 kg total mass).
        const double density = z < 410'000.0 ? UpperMantleDensity
            : z < 660'000.0 ? 3850.0
            : std::lerp(4380.0, 5560.0, (z - 660'000.0) / (MantleShellDepthM - 660'000.0));
        const double mass = density * dz * (outer * outer + outer * inner + inner * inner) / 3.0;
        const double adiabat = exact::exp(SilicateExpansion * Gravity * z / SilicateHeatCapacity);
        // Abe (1997) linear pressure-depth approximation, Nikolaou et al. (2019) Eq. A6.
        bins[i] = {mass, adiabat, (PrimordialSolidusK + SilicateSolidusDepthSlope * z) / adiabat,
                   (PrimordialLiquidusK + 4560.0 * z / 3.0e6) / adiabat};
    }
    return bins;
}();

struct MantleKnot {
    double kelvin;
    double enthalpy;
    double meltMass;
};

const auto EnthalpyCurve = [] {
    // At each depth the melt fraction is linear between solidus and liquidus.
    // Tabulating just those breakpoints makes the enthalpy invertible without a nested solve.
    std::array<MantleKnot, 2 * MantleBins.size() + 2> curve{};
    for (size_t i = 0; i < MantleBins.size(); ++i) {
        curve[2 * i + 1].kelvin = MantleBins[i].solidus;
        curve[2 * i + 2].kelvin = MantleBins[i].liquidus;
    }
    curve.back().kelvin = 10'000.0;
    std::ranges::sort(curve, {}, &MantleKnot::kelvin);
    for (auto& [kelvin, enthalpy, meltMass] : curve) {
        for (const auto [mass, adiabat, solidus, liquidus] : MantleBins) {
            const double melt = std::clamp((kelvin - solidus) / (liquidus - solidus), 0.0, 1.0);
            enthalpy += mass * (SilicateHeatCapacity * adiabat * kelvin + SilicateFusionJkg * melt);
            meltMass += mass * melt;
        }
    }
    return curve;
}();

double lookupMantle(double value, double MantleKnot::*axis, double MantleKnot::*field) {
    const auto above = std::ranges::upper_bound(EnthalpyCurve, value, {}, axis);
    const auto high = std::clamp(above, EnthalpyCurve.begin() + 1, EnthalpyCurve.end() - 1);
    const auto& a = *(high - 1);
    const auto& b = *high;
    return std::lerp(a.*field, b.*field, (value - a.*axis) / (b.*axis - a.*axis));
}

double mantleSolidLogViscosity(double potentialKelvin) {
    const double invT = 1.0 / std::max(500.0, potentialKelvin);
    // Whole-mantle effective convective viscosity (~1.5e21 Pa s at Tp = 1600 K,
    // bridging ~1e21 Pa s upper mantle and ~1e22 Pa s lower mantle; Mitrovica &
    // Forte 2004; Turcotte & Schubert 2014, §6.21; Korenaga 2013).
    static const double referenceLogViscosity = exact::log(1.5e21);
    return referenceLogViscosity + (240'000.0 / 8.314462618) * (invT - 1.0 / ReferenceMantleKelvin);
}

// Mass-weighted melt fraction of the shallow upper-mantle shell (0..242 km, bins 0..1).
double shallowMeltFraction(double potentialKelvin) {
    constexpr size_t ShallowMantleBins = 2;
    double mass = 0.0, meltMass = 0.0;
    for (size_t i = 0; i < ShallowMantleBins; ++i) {
        const auto& bin = MantleBins[i];
        const double f = std::clamp((potentialKelvin - bin.solidus) / (bin.liquidus - bin.solidus), 0.0, 1.0);
        mass += bin.mass;
        meltMass += bin.mass * f;
    }
    return mass > 0.0 ? meltMass / mass : 0.0;
}

// Costa et al. (2009) / Roscoe-Einstein crystal-suspension lock-up weight:
// returns 0 in a fully liquid magma ocean (phi > 0.50) and transitions smoothly (C∞ erf)
// across phi ∈ [0.35, 0.50] so the touching crystal skeleton reaches solid-state creep
// viscosity right at the rheological critical melt fraction phi_c = 0.35 (Monteux et al. 2016).
double solidFrameworkWeight(double potentialKelvin) {
    constexpr double TransitionCenterCrystal = 0.642; // phi = 0.358 midpoint -> locks up solid right across phi_c = 0.35 (Tp ~ 1821 K)
    constexpr double TransitionWidth = 0.016;
    const double crystal = 1.0 - shallowMeltFraction(potentialKelvin);
    return 0.5 * (1.0 + approx::erf((crystal - TransitionCenterCrystal) / TransitionWidth));
}

double effectiveMantleLogViscosity(double potentialKelvin) {
    const double solidLog = mantleSolidLogViscosity(potentialKelvin);
    const double melt = shallowMeltFraction(potentialKelvin);
    if (melt <= 0.05) return solidLog;
    // Silicate liquid viscosity ~0.1-1 Pa·s (Karki & Stixrude 2010; Lebrun et al. 2013)
    // multiplied by Roscoe-Einstein suspension stiffening (1 - X/X_c)^(-2.5), blended
    // via Costa et al. (2009) erf lock-up into solid-state dislocation/diffusion creep.
    constexpr double CriticalCrystal = 0.65;
    const double crystal = 1.0 - melt;
    const double liquidLog = approx::log(0.1) + 4600.0 / std::max(1200.0, potentialKelvin) - 4600.0 / 3000.0;
    const double roscoeTerm = -2.5 * approx::log(std::max(0.05, 1.0 - crystal / CriticalCrystal));
    const double suspLog = liquidLog + roscoeTerm;
    const double wSolid = solidFrameworkWeight(potentialKelvin);
    return std::lerp(suspLog, solidLog, wSolid);
}

double mantleNusselt(double potentialKelvin, double surfaceKelvin, double mobileShare) {
    const double deltaK = std::max(0.0, potentialKelvin - surfaceKelvin);
    if (!(deltaK > 0.0)) return 1.0;
    constexpr double RayleighFactor = SilicateDensity * Gravity * SilicateExpansion
        * MantleShellDepthM * MantleShellDepthM * MantleShellDepthM / Diffusivity;
    const double logVisc = effectiveMantleLogViscosity(potentialKelvin);
    const double rayleigh = RayleighFactor * deltaK / approx::exp(logVisc);
    const double wSolid = solidFrameworkWeight(potentialKelvin);
    // Turbulent magma-ocean convection uses Nu = 0.089 Ra^(1/3) (Priestley 1959; Solomatov 2007),
    // smoothly joining solid mobile-lid scaling Nu = 0.20 Ra^(1/3) (Turcotte & Schubert 2014, §6.21).
    const double mobPrefactor = std::lerp(0.089, 0.20, wSolid);
    const double nuMobile = std::max(1.0, mobPrefactor * approx::cbrt(rayleigh));

    const double mob = std::clamp(mobileShare, 0.0, 1.0);
    const double effMob = std::lerp(1.0, mob, smooth01((wSolid - 0.90) / 0.10));
    if (effMob >= 1.0) return nuMobile;

    // Stagnant-lid convection (Solomatov 1995; Solomatov & Moresi 2000; Korenaga 2013):
    // beneath a locked plate, only the sub-lithospheric rheological temperature scale
    // ΔT_rh ~ 2.4 R Tp² / E_eff participates in asthenospheric convection (Ra_um ~ 15 Ra_eff).
    // Bounded above by nuMobile so small-theta (hot-surface) states never convect faster than mobile lid.
    const double tp = std::max(500.0, potentialKelvin);
    const double theta = std::max(1.0, (120'000.0 / (8.314462618 * tp * tp)) * deltaK);
    const double nuStagnant = std::min(nuMobile,
        std::max(1.0, (0.50 / (theta * approx::cbrt(theta))) * approx::cbrt(rayleigh * 15.0)));
    return std::lerp(nuStagnant, nuMobile, effMob);
}

double interiorFlux(double potentialKelvin, double surfaceKelvin, const LidConductance& lid, double mobileShare) {
    const double boundary = mantleBoundaryDepth(potentialKelvin, surfaceKelvin, mobileShare);
    // Conductive lid and convective TBL use the thicker controlling layer within each column,
    // combined in parallel across the sphere. See the thermal resistance entry in credits/planet.md.
    return SilicateConductivity * (potentialKelvin - surfaceKelvin) * lid.inverseMetres(boundary);
}

// Surface geodynamo dipole intensity (µT) from convective buoyancy power
// (Christensen & Aubert 2006; Nimmo 2015, §8.02). Combines thermal superadiabaticity
// and compositional/latent inner-core buoyancy while the outer core remains liquid.
double geodynamoFieldMicroT(double coreCmbK, double qCmbSurfaceWm2, double innerCoreRadiusM, double dInnerCoreMassKgS) {
    if (innerCoreRadiusM >= 0.98 * CoreRadiusM || qCmbSurfaceWm2 <= 0.0) return 0.0;
    const double qCmbWatts = qCmbSurfaceWm2 * Area;
    // Adiabatic heat flow down the outer-core adiabat (~10 TW at 4000 K; Pozzo et al. 2012; Nimmo 2015).
    const double qAdiabatWatts = 10.0e12 * (coreCmbK / 4000.0);
    const double thermalPower = 0.08 * std::max(0.0, qCmbWatts - qAdiabatWatts);
    // Compositional + latent buoyancy from inner-core freezing (~0.45e6 J/kg gravitational work).
    const double compPower = 0.35 * std::max(0.0, dInnerCoreMassKgS) * 0.45e6;
    const double totalPower = thermalPower + compPower;
    if (!(totalPower > 0.0)) return 0.0;
    // Present Earth reference (~0.8 TW buoyancy power -> ~35 µT surface dipole; Christensen & Aubert 2006).
    const double shellFactor = std::clamp(1.0 - innerCoreRadiusM / CoreRadiusM, 0.0, 1.0);
    return 35.0 * exact::cbrt(totalPower / 0.8e12) * std::sqrt(shellFactor);
}

// Thermodynamically exact specific enthalpy of water phases referenced to liquid at TripleKelvin (273.16 K):
//   - Vapor / supercritical steam: h_vap(T) = L_v(273.16) + c_p_vap * (T - 273.16)
//   - Liquid (T >= 273.16 K):      h_liq(T) = h_vap(T) - L_v(T)  -> exact L_v(T) jump & C⁰ at T_crit (L_v = 0)!
//   - Ice (T < 273.16 K):          h_ice(T) = -L_f + c_p_ice * (T - 273.16) with smooth 2 K melt ramp [271.16, 273.16].
double vaporSpecificEnthalpyJkg(double kelvin) {
    static const double lvTriple = waterVaporisationHeat(TripleKelvin);
    return lvTriple + VaporHeatCapacity * (kelvin - TripleKelvin);
}

double condensedWaterSpecificEnthalpyJkg(double kelvin) {
    if (kelvin >= TripleKelvin) {
        return vaporSpecificEnthalpyJkg(kelvin) - waterVaporisationHeat(kelvin);
    }
    const double meltW = smooth01((kelvin - (TripleKelvin - 2.0)) / 2.0);
    const double hIce = -IceFusionJkg + IceHeatCapacity * (kelvin - TripleKelvin);
    const double hLiq = 4184.0 * (kelvin - TripleKelvin);
    return std::lerp(hIce, hLiq, meltW);
}

struct SurfaceColumn {
    DryGasColumn dry;
    double waterKgM2;
    double dissolvedCarbonKgM2;
    double interiorCondensedKgM2; // bound + slab + magmatic + ice-sheet water sharing condensed enthalpy baseline
    bool magmaOceanOpen;
};

struct SurfacePartition {
    WaterPartition water;
    DryGasColumn dry;
    double mantleCarbonKgM2{};
};

DryGasColumn dryGases(const SpherePlanet& planet) {
    return {planet.state.co2Bar * Bar, planet.state.oxygenBar * Bar};
}

SurfaceColumn surfaceColumn(const SpherePlanet& planet) {
    const DryGasColumn dry = dryGases(planet);
    const double dissolvedCarbonMass = planet.carbon.dissolvedMol * CarbonDioxideMolarKg / Area;
    const double bound = planet.ledger.boundWater * WaterToColumnMass;
    const double crustAndSlab = (planet.ledger.slabWater + planet.ledger.magmaticWater + planet.ledger.iceSheetWater) * WaterToColumnMass;
    const double escaped = planet.ledger.escapedWater * WaterToColumnMass;
    return {dry, planet.ledger.waterInventory * WaterToColumnMass - bound - crustAndSlab - escaped,
            dissolvedCarbonMass, bound + crustAndSlab, !planet.state.magmaOceanClosed};
}

// Total active surface + equilibrating-volatile enthalpy per m².
// Uses the actual atmospheric dry gas column (N₂ + CO₂ + O₂ + dissolved ocean carbon) without
// carrying the unexchanged solid-mantle carbon stock at surface temperature (which would inflate
// dry-atmosphere heat capacity by ~154x). Every non-escaped condensed/interior water stock uses
// condensedWaterSpecificEnthalpyJkg(T) which equals vaporSpecificEnthalpyJkg(T) above T_crit.
double atmosphereEnthalpy(const SurfaceColumn& column, DryGasColumn dry,
                          double vaporKgM2, double liquidKgM2,
                          double dissolvedAndTrappedKgM2, double surfaceKelvin) {
    const double dryTotalMass = std::max(0.0, gasPressures(dry, 0.0).totalPa / Gravity + column.dissolvedCarbonKgM2);
    const double dryEnthalpy = DryHeatCapacity * dryTotalMass * surfaceKelvin;
    const double condensedKgM2 = liquidKgM2 + column.interiorCondensedKgM2 + std::max(0.0, dissolvedAndTrappedKgM2);
    const double waterEnthalpy = vaporKgM2 * vaporSpecificEnthalpyJkg(surfaceKelvin)
                               + condensedKgM2 * condensedWaterSpecificEnthalpyJkg(surfaceKelvin);
    return dryEnthalpy + waterEnthalpy;
}

SurfacePartition surfacePartitionAt(const SurfaceColumn& column, MantleWaterPartition mantle,
                                    MagmaCarbonPartition carbon, double kelvin) {
    const double capacity = column.magmaOceanOpen ? dissolvedWaterCapacity(mantle.meltKgM2) : 0.0;
    const double available = column.waterKgM2 - mantle.trappedKgM2 - mantle.isolatedKgM2;
    if (carbon.mobileKgM2 <= 0.0)
        return {partitionWater(column.dry, kelvin, available, capacity), column.dry, 0.0};
    const auto phase = partitionMagmaVolatiles(column.dry.oxygenWeightPa, kelvin, available, capacity,
                                               carbon.mobileKgM2, carbon.solubilityPerPa);
    return {phase.water, {phase.carbonGasKgM2 * Gravity, column.dry.oxygenWeightPa},
            phase.carbonRockKgM2 * carbon.liquidShare};
}

double incidentShortwaveWm2(double age) {
    const DeepTime sky = deepTimeAt(age);
    const double orbit = sky.earthOrbitAxis > 0.0 ? sky.earthOrbitAxis : EarthOrbitAxis;
    return sky.luminosity / (16.0 * std::numbers::pi * orbit * orbit);
}

double absorbedShortwave(double age, double albedo) {
    return (1.0 - std::clamp(albedo, 0.0, 0.99)) * incidentShortwaveWm2(age);
}

// Precompute latitude-binned ocean/basalt/felsic/magma surface fractions and spatial thermal context
// from committed geometry (strictly seek-deterministic: never reads derived climate fields).
PlanetHeatContext buildHeatContext(const SpherePlanet& planet) {
    PlanetHeatContext prof;
    prof.freezeK = std::clamp(273.15 - 0.054 * std::max(0.0, planet.salinity), 252.0, 273.15);
    prof.mobileLidShare = mobileLidShareFor(planet);
    prof.peakMantleAnomaly = planet.mantle.temp.empty()
        ? 0.0
        : double(*std::max_element(planet.mantle.temp.begin(), planet.mantle.temp.end()));
    if (!planet.felsic.empty()) {
        double felsicM3 = 0.0;
        for (double v : planet.felsic) felsicM3 += v;
        if (planet.sediment.size() == planet.felsic.size()) {
            for (double v : planet.sediment) felsicM3 += v;
        }
        constexpr double ReferenceContinentalFelsicM3 = 7.0e18; // ~35 km x 40% Earth surface
        prof.crustalRadShare = 0.38 * std::clamp(felsicM3 / ReferenceContinentalFelsicM3, 0.0, 1.0);
    } else {
        prof.crustalRadShare = 0.38 * std::clamp(planet.state.felsicMaturity, 0.0, 1.0);
    }
    const bool hasGrid = planet.grid && !planet.elevation.empty() && planet.elevation.size() == size_t(planet.grid->cells);
    if (!hasGrid) {
        const bool wet = planet.surfaceWater > 0.0 || planet.ledger.iceSheetWater > 0.0;
        const double m = planet.state.magmaOceanClosed ? 0.0 : 1.0;
        const double bin = 1.0 / double(PlanetHeatContext::AlbedoBins);
        const double solidBin = (1.0 - m) * bin;
        for (size_t b = 0; b < PlanetHeatContext::AlbedoBins; ++b) {
            prof.oceanShare[b] = wet ? solidBin : 0.0;
            prof.basaltShare[b] = wet ? 0.0 : solidBin;
            prof.felsicShare[b] = 0.0;
            prof.magmaShare[b] = m * bin;
        }
        return prof;
    }
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const bool hasWet = planet.surfaceWater > 0.0 && planet.oceanWet.size() == n;
    const bool hasMagma = planet.magmaShare.size() == n;
    const bool hasFelsic = planet.felsic.size() == n;
    const bool hasSed = planet.sediment.size() == n;
    double totalArea = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double a = grid.area[i];
        totalArea += a;
        const double m = hasMagma ? std::clamp(double(planet.magmaShare[i]), 0.0, 1.0)
                                  : (planet.state.magmaOceanClosed ? 0.0 : 1.0);
        const double absZ = std::clamp(std::abs(grid.centre[i].z), 0.0, 0.999999);
        const size_t bin = std::min(PlanetHeatContext::AlbedoBins - 1,
                                    size_t(absZ * double(PlanetHeatContext::AlbedoBins)));
        prof.magmaShare[bin] += a * m;
        const double solidArea = a * (1.0 - m);
        const bool isOcean = hasWet && planet.oceanWet[i] != 0;
        if (isOcean) {
            prof.oceanShare[bin] += solidArea;
        } else {
            const double fM = ((hasFelsic ? planet.felsic[i] : 0.0) + (hasSed ? planet.sediment[i] : 0.0)) / a;
            const double felsicCover = smooth01((fM - 1.0) / 10.0);
            prof.felsicShare[bin] += solidArea * felsicCover;
            prof.basaltShare[bin] += solidArea * (1.0 - felsicCover);
        }
    }
    if (totalArea > 0.0) {
        const double invA = 1.0 / totalArea;
        for (size_t b = 0; b < PlanetHeatContext::AlbedoBins; ++b) {
            prof.oceanShare[b] *= invA;
            prof.basaltShare[b] *= invA;
            prof.felsicShare[b] *= invA;
            prof.magmaShare[b] *= invA;
        }
    }
    return prof;
}

double bseRadiogenicFlux(double age) {
    // Bulk Silicate Earth 4-isotope radiogenic production (~20 TW = 0.039 W/m² at present;
    // Turcotte & Schubert 2014, Table 4.2; Jaupart et al. 2015).
    return 0.039 * radiogenicHeatAt(age);
}

template<class Residual>
double solveTemperature(double lo, double hi, Residual residual) {
    if (hi - lo <= 1.0e-9) return std::midpoint(lo, hi);
    return illinoisRoot(lo, hi, residual(lo), residual(hi), residual, 60, 1.0e-12);
}

template<class Residual>
double solveSurfaceKelvin(double previous, double maxKelvin, Residual residual) {
    constexpr double MinKelvin = 100.0;
    if (!std::isfinite(previous) || !std::isfinite(maxKelvin)) return MinKelvin;
    double near = std::clamp(previous, MinKelvin, maxKelvin);
    double fNear = residual(near);
    if (!std::isfinite(fNear) || fNear == 0.0) return near;
    const double direction = fNear > 0.0 ? 1.0 : -1.0;

    // The atmosphere can have multiple equilibria. Follow the direction of
    // the current heat imbalance to the first stable branch it reaches.
    for (;;) {
        const double spacing = near < 700.0 ? 5.0 : 0.05 * near;
        const double far = std::clamp(near + direction * spacing, MinKelvin, maxKelvin);
        if (far == near) return near;
        const double fFar = residual(far);
        if (direction * fFar <= 0.0) {
            if (near < far) return illinoisRoot(near, far, fNear, fFar, residual, 60, 1.0e-12);
            return illinoisRoot(far, near, fFar, fNear, residual, 60, 1.0e-12);
        }
        near = far;
        fNear = fFar;
    }
}

void setSurface(SpherePlanet& planet, const SurfaceColumn& column, const LidConductance& lid,
                const PlanetHeatContext& ctx, const PlanetClouds& clouds,
                MantleWaterPartition mantleWater, MagmaCarbonPartition carbon, double kelvin,
                double incidentWm2, bool hasWater, double mobileShare, double peakAnomaly) {
    const auto surface = surfacePartitionAt(column, mantleWater, carbon, kelvin);
    const auto& water = surface.water;
    // Linearize the flux balance at the solved boundary, including atmospheric horizontal
    // heat-transport conductance g_atm ∝ P^(2/3) (Showman et al. 2013; Koll & Abbot 2016) so thick
    // steam plateaus never spike surfaceThermalResponse to 1.0 (±200 K surface swings).
    const double mantle = planet.state.mantlePotentialKelvin;
    const double conduction = interiorFlux(mantle, kelvin - 1.0, lid, mobileShare)
                            - interiorFlux(mantle, kelvin + 1.0, lid, mobileShare);
    const auto surfHi = surfacePartitionAt(column, mantleWater, carbon, kelvin + 1.0);
    const auto surfLo = surfacePartitionAt(column, mantleWater, carbon, kelvin - 1.0);
    const double radiation =
        evaluatePlanetRadiation(ctx, clouds, surfHi.dry, surfHi.water.vaporKgM2, surfHi.water.liquidKgM2,
                                kelvin + 1.0, incidentWm2, hasWater).outgoingWm2
      - evaluatePlanetRadiation(ctx, clouds, surfLo.dry, surfLo.water.vaporKgM2, surfLo.water.liquidKgM2,
                                kelvin - 1.0, incidentWm2, hasWater).outgoingWm2;
    const double pBar = std::max(0.01, gasPressures(surface.dry, water.vaporKgM2).totalPa / Bar);
    // Horizontal atmospheric heat-transport conductance g_atm ∝ P^(2/3) (Showman et al. 2013;
    // Koll & Abbot 2016: ρ c_p U H / R with U ∝ P^(-1/3)): ~1.5 W/(m² K) at 1 bar, ~63 W/(m² K)
    // on a 270-bar steam plateau so surfaceThermalResponse never spikes to 1.0.
    const double atmHorizontalConductance = 1.5 * approx::cbrt(pBar * pBar);
    planet.state.surfaceThermalResponse = conduction > 0.0
        ? conduction / (conduction + std::max(0.0, radiation) + 2.0 * atmHorizontalConductance)
        : 0.0;
    planet.surfaceKelvin = kelvin;
    planet.state.equilibratingMeltKgM2 = mantleWater.meltKgM2;
    planet.ledger.dissolvedWater = (water.dissolvedKgM2 + mantleWater.isolatedKgM2) / WaterToColumnMass;
    planet.ledger.trappedWater = mantleWater.trappedKgM2 / WaterToColumnMass;
    planet.surfaceWater = water.liquidKgM2 / WaterToColumnMass;
    if (carbon.mobileKgM2 > 0.0)
        commitMagmaCarbon(planet, surface.dry.carbonWeightPa / Gravity, surface.mantleCarbonKgM2);

    // Reversible magma-ocean rheological lock-up unified at phi_c = 0.35 (Monteux et al. 2016):
    // closes once shallow melt drops below 0.35 and peak surface cools below the 0.35 melt boundary,
    // and reopens during Red Giant remelting (melt > 0.40 or surface >= liquidus).
    const double shallowMelt = shallowMeltFraction(mantle);
    constexpr double StiffBoundaryK = PrimordialSolidusK + 0.35 * (PrimordialLiquidusK - PrimordialSolidusK);
    if (!planet.state.magmaOceanClosed) {
        planet.state.magmaOceanClosed = shallowMelt <= 0.35
            && kelvin + planet.state.surfaceThermalResponse * peakAnomaly <= StiffBoundaryK;
    } else if (shallowMelt > 0.40 || kelvin >= PrimordialLiquidusK) {
        planet.state.magmaOceanClosed = false;
    }
    if (planet.state.magmaOceanClosed) planet.carbon.equilibratingMol = 0.0;
}

} // namespace

double mantleSolidFraction(double potentialKelvin) {
    return solidFrameworkWeight(potentialKelvin);
}

double mantleBoundaryDepth(double potentialKelvin, double surfaceKelvin, double mobileShare) {
    return MantleShellDepthM / mantleNusselt(potentialKelvin, surfaceKelvin, mobileShare);
}

double mantleConvectionSpeed(double potentialKelvin, double surfaceKelvin) {
    // Solid-framework motion drives the geological field. The same shallow
    // melt transition that increases heat transport limits this coupling.
    const double solidWeight = solidFrameworkWeight(potentialKelvin);
    if (solidWeight <= 1.0e-6) return 0.0;
    // The mobile-lid U ∝ Ra^(2/3) scaling is equivalent to Nu² in the
    // convecting branch (Foley & Bercovici 2014, credits/planet.md).
    constexpr double ReferenceSurfaceKelvin = 288.0;
    static const double referenceNu = mantleNusselt(ReferenceMantleKelvin, ReferenceSurfaceKelvin, 1.0);
    const double nu = mantleNusselt(potentialKelvin, surfaceKelvin, 1.0);
    return solidWeight * ReferenceMantleSpeedMPerYear * (nu * nu - 1.0) / (referenceNu * referenceNu - 1.0);
}

double mantleSolidViscosityRatio(double potentialKelvin) {
    return approx::exp(mantleSolidLogViscosity(potentialKelvin) - mantleSolidLogViscosity(ReferenceMantleKelvin));
}

double mantleEnthalpyJm2(double potentialKelvin) {
    return lookupMantle(potentialKelvin, &MantleKnot::kelvin, &MantleKnot::enthalpy);
}

double mantlePotentialFromEnthalpy(double enthalpyJm2) {
    return lookupMantle(enthalpyJm2, &MantleKnot::enthalpy, &MantleKnot::kelvin);
}

double innerCoreRadiusForKelvin(double coreCmbKelvin) {
    return innerCoreRadiusM(coreCmbKelvin);
}

double mantleMeltMassKgM2(double potentialKelvin) {
    return lookupMantle(potentialKelvin, &MantleKnot::kelvin, &MantleKnot::meltMass);
}

double mantleSolidMassKgM2(double potentialKelvin) {
    static const double mass = std::accumulate(MantleBins.begin(), MantleBins.end(), 0.0,
        [](double sum, const MantleBin& bin) { return sum + bin.mass; });
    return std::max(0.0, mass - mantleMeltMassKgM2(potentialKelvin));
}

double surfaceEnthalpyJm2(const SpherePlanet& planet) {
    const auto column = surfaceColumn(planet);
    const double dissolvedAndTrapped = (planet.ledger.dissolvedWater + planet.ledger.trappedWater) * WaterToColumnMass;
    return atmosphereEnthalpy(column, column.dry, vaporWaterVolume(planet) * WaterToColumnMass,
                              planet.surfaceWater * WaterToColumnMass, dissolvedAndTrapped,
                              planet.surfaceKelvin);
}

double planetTropopauseKelvin(const SpherePlanet& planet) {
    return radiativeSkinKelvin(absorbedShortwave(planet.time, planet.state.bondAlbedo));
}

void updateSurfaceBoilingPoint(SpherePlanet& planet) {
    planet.state.surfacePressurePa = gasPressures(dryGases(planet), vaporWaterVolume(planet) * WaterToColumnMass).totalPa;
    planet.state.boilingKelvin = boilingPointK(planet.state.surfacePressurePa);
}

double mobileLidShareFor(const SpherePlanet& planet) {
    if (!planet.state.magmaOceanClosed || !planet.grid || !planet.tectonics.nucleated) return 1.0;
    // Area-weighted RMS lid speed governs the global mobile-to-stagnant lid transition
    // (rather than a single outlier cell peak velocity).
    const double speed = planet.rmsLidSpeedMPerYear > 0.0
        ? planet.rmsLidSpeedMPerYear
        : planet.peakLidSpeedMPerYear;
    return smooth01((speed - 0.001) / 0.009);
}

PlanetHeatContext planetHeatContext(const SpherePlanet& planet) {
    return buildHeatContext(planet);
}

void initializePlanetHeat(SpherePlanet& planet) {
    const SurfaceColumn column = surfaceColumn(planet);
    const LidConductance lid = lidConductance(planet);
    const PlanetHeatContext ctx = buildHeatContext(planet);
    const bool hasWater = planet.ledger.waterInventory > planet.ledger.escapedWater;
    const double potentialK = planet.state.mantlePotentialKelvin;
    const double mobileShare = ctx.mobileLidShare;
    const double incidentWm2 = incidentShortwaveWm2(0.0);
    planet.state.equilibratingMeltKgM2 = mantleMeltMassKgM2(potentialK);
    const auto mantle = mantleWaterAt(planet, potentialK);
    const auto carbon = magmaCarbonAt(planet, mantle.meltKgM2);

    PlanetClouds clouds;
    const auto evalInit = [&](double candidate) {
        const auto surface = surfacePartitionAt(column, mantle, carbon, candidate);
        const auto rad = evaluatePlanetRadiation(ctx, clouds, surface.dry,
                                                 surface.water.vaporKgM2, surface.water.liquidKgM2,
                                                 candidate, incidentWm2, hasWater);
        const double res = interiorFlux(potentialK, candidate, lid, mobileShare) + rad.absorbedWm2 - rad.outgoingWm2;
        return std::tuple{rad, res, surface};
    };
    double kelvin = solveSurfaceKelvin(potentialK, potentialK + 400.0, [&](double candidate) {
        return std::get<1>(evalInit(candidate));
    });
    const auto [clearRad, unusedClearRes, surf0] = evalInit(kelvin);
    (void)clearRad; (void)unusedClearRes;
    clouds = preparePlanetClouds(ctx, surf0.dry, surf0.water.vaporKgM2, kelvin, incidentWm2,
                                 std::max(0.0, interiorFlux(potentialK, kelvin, lid, mobileShare)), hasWater);
    if (clouds.stock.massKgM2() > 0.0) {
        kelvin = solveSurfaceKelvin(kelvin, potentialK + 400.0, [&](double candidate) {
            return std::get<1>(evalInit(candidate));
        });
    }
    const auto [finalRad, unusedRes, unusedSurf] = evalInit(kelvin);
    (void)unusedRes; (void)unusedSurf;
    planet.state.bondAlbedo = finalRad.bondAlbedo;
    setSurface(planet, column, lid, ctx, clouds, mantle, carbon, kelvin, incidentWm2, hasWater,
               mobileShare, ctx.peakMantleAnomaly);
    planet.state.mantleHeatFlux = interiorFlux(potentialK, kelvin, lid, mobileShare);
    planet.state.innerCoreRadiusM = innerCoreRadiusForKelvin(planet.state.coreKelvin);
    planet.state.cmbHeatFlux = cmbHeatFluxSurfaceWm2(planet.state.coreKelvin, potentialK);
    planet.state.magneticFieldMicroT = geodynamoFieldMicroT(planet.state.coreKelvin, planet.state.cmbHeatFlux,
                                                            planet.state.innerCoreRadiusM, 0.0);
    updateSurfaceBoilingPoint(planet);
}

PlanetHeatFlux stepPlanetHeat(SpherePlanet& planet, double midAge, double seconds,
                              const LidConductance& lid, const PlanetHeatContext* context) {
    const SurfaceColumn column = surfaceColumn(planet);
    const PlanetHeatContext localCtx = context ? *context : buildHeatContext(planet);
    const bool hasWater = (planet.ledger.waterInventory - planet.ledger.escapedWater) > 0.0
                       || planet.surfaceWater > 0.0 || planet.ledger.iceSheetWater > 0.0;
    const double oldPotential = planet.state.mantlePotentialKelvin;
    const double oldSurfaceE = surfaceEnthalpyJm2(planet);
    const double oldMantleE = mantleEnthalpyJm2(oldPotential);
    const double mobileShare = localCtx.mobileLidShare;
    const double incidentWm2 = incidentShortwaveWm2(midAge);

    // Prepare deep convective and marine stratocumulus cloud decks outside the
    // surface-temperature root solve, using the equilibrium vapor at surfaceKelvin.
    const auto cloudsAt = [&](double refKelvin, double refPotential, double refInteriorWm2) {
        const auto mW = mantleWaterAt(planet, refPotential);
        const auto mC = magmaCarbonAt(planet, mW.meltKgM2);
        const auto sP = surfacePartitionAt(column, mW, mC, refKelvin);
        return preparePlanetClouds(localCtx, sP.dry, sP.water.vaporKgM2, refKelvin, incidentWm2,
                                   std::max(0.0, refInteriorWm2), hasWater);
    };
    PlanetClouds clouds = cloudsAt(planet.surfaceKelvin, oldPotential, planet.state.mantleHeatFlux);

    // Separate crustal U/Th/K radiogenics (~7-8 TW on mature Earth) from depleted mantle
    // radiogenics (~12-13 TW) and couple an explicit finite core thermal reservoir (Barnes et al. 2020; Nimmo 2015).
    const double bseRad = bseRadiogenicFlux(midAge);
    const double crustalShare = localCtx.crustalRadShare;
    const double crustalRad = bseRad * crustalShare;
    const double mantleRad = bseRad - crustalRad;

    if (!(seconds > 0.0) || !std::isfinite(seconds)) {
        const double oldCoreK = planet.state.coreKelvin > 0.0 ? planet.state.coreKelvin : 5250.0;
        const double cmbFlux0 = cmbHeatFluxSurfaceWm2(oldCoreK, oldPotential);
        const auto mW = mantleWaterAt(planet, oldPotential);
        const auto mC = magmaCarbonAt(planet, mW.meltKgM2);
        const auto sP = surfacePartitionAt(column, mW, mC, planet.surfaceKelvin);
        const auto rad = evaluatePlanetRadiation(localCtx, clouds, sP.dry, sP.water.vaporKgM2,
                                                 sP.water.liquidKgM2, planet.surfaceKelvin, incidentWm2, hasWater);
        const double qInt = interiorFlux(oldPotential, planet.surfaceKelvin, lid, mobileShare);
        const double cond = qInt > 0.0 ? std::max(0.0, qInt - 0.5 * crustalRad) : qInt;
        return {rad.absorbedWm2, rad.outgoingWm2, cond + crustalRad + planet.state.heatPipeFlux,
                bseRad + cmbFlux0, cond, mantleBoundaryDepth(oldPotential, planet.surfaceKelvin, mobileShare)};
    }

    // Advance finite core thermal reservoir via simultaneous implicit core-mantle exchange.
    const double oldCoreK = planet.state.coreKelvin > 0.0 ? planet.state.coreKelvin : 5250.0;
    const double oldIcR = innerCoreRadiusM(oldCoreK);
    const CoreHeatExchange coreEx = exchangeCoreHeat(oldCoreK, oldPotential, seconds);
    const double newCoreK = coreEx.boundaryKelvin;
    const double cmbFlux = seconds > 0.0
        ? coreEx.toMantleJm2 / seconds
        : cmbHeatFluxSurfaceWm2(oldCoreK, oldPotential);
    const double newIcR = innerCoreRadiusM(newCoreK);
    const double dIcMassKgS = seconds > 0.0
        ? CoreMassKg * std::max(0.0, (newIcR * newIcR * newIcR - oldIcR * oldIcR * oldIcR)
                                     / (CoreRadiusM * CoreRadiusM * CoreRadiusM)) / seconds
        : 0.0;

    const double totalInteriorSource = bseRad + cmbFlux;
    const double drivingEnergy = oldMantleE + seconds * (mantleRad + cmbFlux - planet.state.magmaExtractionFlux);
    const double drivingTemperature = mantlePotentialFromEnthalpy(drivingEnergy);
    const double advected = planet.state.heatPipeFlux;

    struct Exchange {
        double potential;
        double conductive;
        double absorbed;
        double albedo;
        double skinKelvin;
        double outgoing;
        MantleWaterPartition mantle;
        MagmaCarbonPartition carbon;
        double residual;
    };
    // Continental crustal radiogenic heat generated inside the upper conductive lithosphere
    // blankets the underlying mantle (1D steady conduction reduces mantle conductive loss by
    // ~0.5 * crustalRad while total surface heat flow remains q_mantle + crustalRad; Jaupart et al. 2015).
    const double crustalBlanket = 0.5 * crustalRad;
    // Evaluate residual with a given cloud deck, or linearly blended between two
    // endpoint cloud decks over a narrow bracket [lo, hi] so illinoisRoot sees a
    // C0-continuous residual without calling preparePlanetClouds inside inner iterations.
    const auto stateWithBlend = [&](double kelvin, const PlanetClouds& cLo, const PlanetClouds& cHi, double blendW) {
        const auto mantleRes = [&](double t) {
            const double qInt = interiorFlux(t, kelvin, lid, mobileShare);
            const double mantleLoss = qInt > 0.0 ? std::max(0.0, qInt - crustalBlanket) : qInt;
            return drivingEnergy - mantleEnthalpyJm2(t) - seconds * mantleLoss;
        };
        const double pLo = std::min(kelvin, drivingTemperature);
        const double pHi = std::max(kelvin, drivingTemperature);
        double potential;
        if (pHi - pLo <= 1.0e-9) {
            potential = std::midpoint(pLo, pHi);
        } else {
            // Try tight +/- 25 K bracket around oldPotential before falling back to full [pLo, pHi].
            const double tLo = std::clamp(oldPotential - 25.0, pLo, pHi);
            const double tHi = std::clamp(oldPotential + 25.0, pLo, pHi);
            const double ftLo = mantleRes(tLo);
            const double ftHi = (tHi > tLo) ? mantleRes(tHi) : ftLo;
            if (ftLo >= 0.0 && ftHi <= 0.0) {
                potential = (tHi - tLo <= 1.0e-9) ? std::midpoint(tLo, tHi)
                    : illinoisRoot(tLo, tHi, ftLo, ftHi, mantleRes, 60, 1.0e-12);
            } else {
                potential = solveTemperature(pLo, pHi, mantleRes);
            }
        }
        const double conductive = (drivingEnergy - mantleEnthalpyJm2(potential)) / seconds;
        const auto mantle = mantleWaterAt(planet, potential);
        const auto carbon = magmaCarbonAt(planet, mantle.meltKgM2);
        const auto surface = surfacePartitionAt(column, mantle, carbon, kelvin);
        auto rad = evaluatePlanetRadiation(localCtx, cLo, surface.dry,
                                           surface.water.vaporKgM2, surface.water.liquidKgM2,
                                           kelvin, incidentWm2, hasWater);
        if (blendW > 0.0) {
            const auto radHi = evaluatePlanetRadiation(localCtx, cHi, surface.dry,
                                                       surface.water.vaporKgM2, surface.water.liquidKgM2,
                                                       kelvin, incidentWm2, hasWater);
            rad.bondAlbedo = std::fma(blendW, radHi.bondAlbedo - rad.bondAlbedo, rad.bondAlbedo);
            rad.absorbedWm2 = std::fma(blendW, radHi.absorbedWm2 - rad.absorbedWm2, rad.absorbedWm2);
            rad.skinKelvin = std::fma(blendW, radHi.skinKelvin - rad.skinKelvin, rad.skinKelvin);
            rad.outgoingWm2 = std::fma(blendW, radHi.outgoingWm2 - rad.outgoingWm2, rad.outgoingWm2);
        }
        const double dissolvedAndTrapped = surface.water.dissolvedKgM2 + mantle.isolatedKgM2 + mantle.trappedKgM2;
        const double energy = atmosphereEnthalpy(column, surface.dry, surface.water.vaporKgM2,
                                                 surface.water.liquidKgM2, dissolvedAndTrapped, kelvin);
        return Exchange{potential, conductive, rad.absorbedWm2, rad.bondAlbedo, rad.skinKelvin, rad.outgoingWm2,
                        mantle, carbon,
                        conductive + crustalRad + advected + rad.absorbedWm2 - rad.outgoingWm2
                            - (energy - oldSurfaceE) / seconds};
    };

    const double maxSkinK = radiativeSkinKelvin(absorbedShortwave(midAge, 0.04));
    const double maxBracketK = std::max({planet.surfaceKelvin, oldPotential, maxSkinK * 2.0}) + 600.0;
    constexpr double MinKelvin = 100.0;

    // Bracket the root using temperature-consistent clouds at each stepping node
    // (preventing stale clouds from overshooting across climate bifurcations), then
    // converge inside the narrow bracket with smoothly blended endpoint cloud decks.
    double near = std::clamp(planet.surfaceKelvin, MinKelvin, maxBracketK);
    PlanetClouds cloudsNear = clouds;
    auto exNear = stateWithBlend(near, cloudsNear, cloudsNear, 0.0);
    double kelvin = near;
    auto exchange = exNear;
    if (std::isfinite(exNear.residual) && exNear.residual != 0.0) {
        const double direction = exNear.residual > 0.0 ? 1.0 : -1.0;
        for (;;) {
            const double spacing = near < 700.0 ? 5.0 : 0.05 * near;
            const double far = std::clamp(near + direction * spacing, MinKelvin, maxBracketK);
            if (far == near) {
                kelvin = near;
                clouds = cloudsNear;
                exchange = exNear;
                break;
            }
            PlanetClouds cloudsFar = cloudsAt(far, exNear.potential, exNear.conductive + crustalRad + advected);
            const auto exFar = stateWithBlend(far, cloudsFar, cloudsFar, 0.0);
            if (!std::isfinite(exFar.residual)) {
                kelvin = near;
                clouds = cloudsNear;
                exchange = exNear;
                break;
            }
            if (direction * exFar.residual <= 0.0) {
                const double lo = std::min(near, far);
                const double hi = std::max(near, far);
                const PlanetClouds& cLo = near < far ? cloudsNear : cloudsFar;
                const PlanetClouds& cHi = near < far ? cloudsFar : cloudsNear;
                const double fLo = near < far ? exNear.residual : exFar.residual;
                const double fHi = near < far ? exFar.residual : exNear.residual;
                const double span = hi - lo;
                kelvin = illinoisRoot(lo, hi, fLo, fHi, [&](double candidate) {
                    const double w = span > 0.0 ? std::clamp((candidate - lo) / span, 0.0, 1.0) : 0.0;
                    return stateWithBlend(candidate, cLo, cHi, w).residual;
                }, 60, 1.0e-12);
                const double wFinal = span > 0.0 ? std::clamp((kelvin - lo) / span, 0.0, 1.0) : 0.0;
                exchange = stateWithBlend(kelvin, cLo, cHi, wFinal);
                clouds = cloudsAt(kelvin, exchange.potential, exchange.conductive + crustalRad + advected);
                break;
            }
            near = far;
            cloudsNear = std::move(cloudsFar);
            exNear = exFar;
        }
    }
    planet.state.mantlePotentialKelvin = exchange.potential;
    planet.state.bondAlbedo = exchange.albedo;
    planet.state.coreKelvin = newCoreK;
    planet.state.innerCoreRadiusM = newIcR;
    planet.state.cmbHeatFlux = cmbFlux;
    planet.state.magneticFieldMicroT = geodynamoFieldMicroT(newCoreK, cmbFlux, newIcR, dIcMassKgS);
    planet.state.mantleHeatFlux = exchange.conductive + crustalRad + advected;
    setSurface(planet, column, lid, localCtx, clouds, exchange.mantle, exchange.carbon, kelvin,
               incidentWm2, hasWater, mobileShare, localCtx.peakMantleAnomaly);
    const double absorbed = exchange.absorbed;
    const double skinKelvin = exchange.skinKelvin;

    // Hunten (1973) diffusion-limited + Watson et al. (1981) / Ribas et al. (2005) XUV/EUV
    // energy-limited H escape driven by actual tropopause H₂O mixing ratio f_H2O(T_strat, P_total),
    // conserving stoichiometric O₂ (8/9 of escaped H₂O mass) against magma-ocean and volcanic FeO sinks.
    double outgoingFlux = exchange.outgoing;
    if (seconds > 0.0) {
        const double vaporM3 = vaporWaterVolume(planet);
        if (vaporM3 > 0.0) {
            const double vaporKgM2 = vaporM3 * WaterToColumnMass;
            const auto pressures = gasPressures(dryGases(planet), vaporKgM2);
            const double totalPa = std::max(1.0, pressures.totalPa);
            const double surfMixing = pressures.vaporPa / totalPa;
            // Cold-trap mixing ratio at the radiative tropopause (Murphy & Koop 2005 ice saturation
            // below 273 K), opening smoothly into the moist/runaway greenhouse when H₂O becomes a
            // major atmospheric constituent (Kasting 1988; Wordsworth & Pierrehumbert 2013:
            // high background CO₂/N₂ pressure protects the cold trap until surfMixing > 0.10).
            const double tropSatPa = saturatedWaterPressurePa(std::max(180.0, skinKelvin));
            const double coldTrapMixing = std::min(surfMixing, tropSatPa / totalPa);
            const double moistOpen = smooth01((surfMixing - 0.10) / 0.35);
            const double tropMixing = std::min(surfMixing, std::max(coldTrapMixing, surfMixing * moistOpen));

            // Hunten (1973) diffusion-limited H₂O-equivalent escape (~3.0e-9 * f_H2O kg/(m² s)).
            const double diffLimitKgM2s = 3.0e-9 * tropMixing;
            // Ribas et al. (2005) solar XUV decay (t_sun/4.57 Gyr)^(-1.23) + post-main-sequence
            // EUV/FUV photolysis growth (Ramirez & Kaltenegger 2016) with Watson et al. (1981)
            // energy-limited escape (~2.2e-11 kg/(m² s) at 1x modern XUV).
            const DeepTime sky = deepTimeAt(midAge);
            const double xuvAgeRatio = std::max(0.08e9, sky.sunAge) / SunAgeToday;
            const double orbitRatio = EarthOrbitAxis / std::max(EarthOrbitAxis, sky.earthOrbitAxis);
            const double lumRatio = sky.luminosity / SolarLuminosity;
            const double xuvScale = exact::pow(xuvAgeRatio, -1.23) * (orbitRatio * orbitRatio);
            const double euvScale = std::max(xuvScale, 3.0 * lumRatio * orbitRatio * orbitRatio);
            const double xuvLimitKgM2s = 2.2e-11 * euvScale;
            const double escapeRate = (diffLimitKgM2s > 0.0 && xuvLimitKgM2s > 0.0)
                ? (diffLimitKgM2s * xuvLimitKgM2s) / (diffLimitKgM2s + xuvLimitKgM2s)
                : 0.0;
            const double lostKgM2 = std::min(vaporKgM2, escapeRate * seconds);
            if (lostKgM2 > 0.0) {
                const double energyBefore = surfaceEnthalpyJm2(planet);
                planet.ledger.escapedWater += lostKgM2 / WaterToColumnMass;
                // Stoichiometric O₂ production: 16 / 18.015 of escaped H₂O mass.
                // Exposed molten magma-ocean FeO rapidly scrubs ~98% of abiotic O₂ (Schaefer et al. 2016).
                constexpr double O2PerH2OMass = 15.999 / 18.015;
                const double producedO2KgM2 = lostKgM2 * O2PerH2OMass;
                const double magmaSinkShare = planet.state.magmaOceanClosed ? 0.0 : 0.98;
                const double netO2KgM2 = producedO2KgM2 * (1.0 - magmaSinkShare);
                const double currentO2KgM2 = planet.state.oxygenBar * Bar / Gravity;
                planet.state.oxygenBar = std::max(0.0, currentO2KgM2 + netO2KgM2) * Gravity / Bar;
                const double energyAfter = surfaceEnthalpyJm2(planet);
                outgoingFlux += (energyBefore - energyAfter) / seconds;
            }
        }
        // Exposed molten magma ocean (e.g. Red Giant surface remelting) scrubs pre-existing
        // abiotic O₂ via FeO oxidation even after atmospheric water is exhausted (Schaefer et al. 2016).
        if (!planet.state.magmaOceanClosed && planet.state.oxygenBar > 0.0) {
            const double energyBefore = surfaceEnthalpyJm2(planet);
            const double scrubFrac = -exact::expm1(-seconds / (1.0e5 * JulianYear));
            planet.state.oxygenBar = std::max(0.0, planet.state.oxygenBar * (1.0 - scrubFrac));
            const double energyAfter = surfaceEnthalpyJm2(planet);
            outgoingFlux += (energyBefore - energyAfter) / seconds;
        }
        // Volcanic basalt FeO (~8 wt% FeO -> ~0.009 kg O₂/kg rock) scrubs residual abiotic O₂
        // even after atmospheric water is exhausted.
        if (planet.state.oxygenBar > 0.0 && planet.state.volcanicExtrusionKgM2s > 0.0) {
            const double energyBefore = surfaceEnthalpyJm2(planet);
            const double volcFeOSinkKgM2 = 0.009 * planet.state.volcanicExtrusionKgM2s * seconds;
            const double currentO2KgM2 = planet.state.oxygenBar * Bar / Gravity;
            planet.state.oxygenBar = std::max(0.0, currentO2KgM2 - volcFeOSinkKgM2) * Gravity / Bar;
            const double energyAfter = surfaceEnthalpyJm2(planet);
            outgoingFlux += (energyBefore - energyAfter) / seconds;
        }
    }
    updateSurfaceBoilingPoint(planet);
    return {absorbed, outgoingFlux, planet.state.mantleHeatFlux, totalInteriorSource, exchange.conductive,
            mantleBoundaryDepth(exchange.potential, kelvin, mobileShare)};
}

} // namespace derivean::sim
