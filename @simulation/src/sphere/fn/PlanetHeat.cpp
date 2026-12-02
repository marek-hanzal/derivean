// Coupled core, mantle and surface energy solve (878 lines). Core cooling,
// inner-core crystallization, crustal/mantle radiogenics, Costa suspension
// rheology, Solomatov stagnant-lid transition, coupled SW+LW clouds, and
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
#include "sphere/fn/LidConductance.hpp"
#include "sphere/fn/MantleWater.hpp"
#include "sphere/fn/PlanetCarbon.hpp"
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
constexpr double StefanBoltzmann = 5.670374419e-8;
constexpr double TripleKelvin = 273.16;
constexpr double IceFusionJkg = 333'550.0;
constexpr double IceHeatCapacity = 2100.0;    // J/(kg K)
constexpr double VaporHeatCapacity = 2000.0;  // J/(kg K)
constexpr double DryHeatCapacity = 1000.0;    // J/(kg K), N₂/CO₂/O₂ sensible heat

// Core physical constants (PREM, Dziewonski & Anderson 1981; Nimmo 2015, §8.02; Labrosse 2015).
constexpr double CoreRadiusM = 3.480e6;
constexpr double CoreCmbArea = 4.0 * std::numbers::pi * CoreRadiusM * CoreRadiusM;
constexpr double CoreMassKg = 1.935e24;
constexpr double CoreHeatCapacityJkgK = 840.0;
// Adiabatic temperature factor ∫ ρ c_p (T(r)/T_cmb) dV ≈ 1.25 M_core c_p (Labrosse 2015, §2.1).
constexpr double CoreAdiabaticFactor = 1.25;
constexpr double CoreHeatCapacityJm2K = (CoreAdiabaticFactor * CoreMassKg * CoreHeatCapacityJkgK) / Area;
constexpr double CoreEffectiveLatentJkg = 1.05e6; // latent + compositional gravitational release (Nimmo 2015 Table 3)
constexpr double InnerCoreOnsetCmbK = 4150.0;     // CMB temperature when Fe-Ni inner core nucleates (~1.0-1.3 Ga before present)
constexpr double CoreFreezeSpanK = 1950.0;        // CMB cooling below onset for complete core solidification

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

const double CmbAdiabatFactor = exact::exp(SilicateExpansion * Gravity * MantleShellDepthM / SilicateHeatCapacity);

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

// Lower-mantle CMB thermal boundary-layer heat flux per planet surface area
// (Lay et al. 2008; Nimmo 2015, Eq. 51). Positive when heat flows from core into mantle.
double cmbHeatFluxSurfaceWm2(double coreCmbKelvin, double potentialKelvin) {
    const double mantleCmbK = potentialKelvin * CmbAdiabatFactor;
    const double dT = coreCmbKelvin - mantleCmbK;
    if (std::abs(dT) < 1.0e-6) return 0.0;
    const double tBl = std::max(1200.0, 0.5 * (mantleCmbK + coreCmbKelvin));
    // Lower-mantle bridgmanite viscosity (~3.2e21 Pa s at 3250 K; Mitrovica & Forte 2004; Tackley 2012),
    // yielding ~12-14 TW modern CMB heat flow (Lay et al. 2008; Nimmo 2015 Table 3).
    const double etaCmb = 3.2e21 * approx::exp((200'000.0 / 8.314462618) * (1.0 / tBl - 1.0 / 3250.0));
    constexpr double KappaLm = 2.0e-6; // m²/s lower-mantle thermal diffusivity (Ohta et al. 2012)
    constexpr double RaCritCmb = 1000.0;
    constexpr double RhoLm = 5500.0;
    constexpr double GravityCmb = 10.6;
    constexpr double AlphaLm = 1.0e-5;
    constexpr double CondLm = 10.0;    // W/(m K) lower-mantle thermal conductivity
    const double delta = std::clamp(
        approx::cbrt(KappaLm * etaCmb * RaCritCmb / (RhoLm * GravityCmb * AlphaLm * std::abs(dT))),
        40'000.0, 1.5e6);
    const double qCmb = CondLm * dT / delta;
    return qCmb * (CoreCmbArea / Area);
}

double solveCoreKelvin(double targetEnergyJm2) {
    // coreEnthalpyJm2(T) is strictly increasing for all T > 0.
    constexpr double MinCoreK = 300.0;
    constexpr double MaxCoreK = 12'000.0;
    const double eMin = coreEnthalpyJm2(MinCoreK);
    if (targetEnergyJm2 <= eMin) return MinCoreK;
    const double eMax = coreEnthalpyJm2(MaxCoreK);
    if (targetEnergyJm2 >= eMax) return MaxCoreK;
    return illinoisRoot(MinCoreK, MaxCoreK, targetEnergyJm2 - eMin, targetEnergyJm2 - eMax,
                        [&](double k) { return targetEnergyJm2 - coreEnthalpyJm2(k); }, 48, 1.0e-9);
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

double outgoingLongwave(const SurfacePartition& surface, double kelvin, double skinKelvin) {
    const auto& water = surface.water;
    const GasPressures pressure = gasPressures(surface.dry, water.vaporKgM2);
    // The reference grid describes the total surface reservoir in partial
    // pressure units using the actual gas mixture's molar mass.
    const double waterColumnPa = Gravity * (water.vaporKgM2 + water.liquidKgM2) * pressure.waterWeightToPartial;
    const double clearSky = planetLongwave(kelvin, pressure.vaporPa, pressure.carbonPa, waterColumnPa, skinKelvin);
    // Coupled cloud greenhouse trapping (Stephens et al. 2012; Loeb et al. 2018):
    // clouds trap longwave radiation only proportional to (clearSky - σ T_strat⁴), so
    // optically thick CO₂ atmospheres never invert OLR and d(OLR)/dT > 0 holds everywhere.
    // On modern Earth (288 K, 400 ppm, T_strat = 205 K) this gives ~16.3 W/m² matching CERES.
    const double wetWeight = smooth01((waterColumnPa - 1.0e3) / 9.0e3);
    const double steamOut = 1.0 - smooth01((kelvin - 340.0) / 100.0);
    const double s2 = skinKelvin * skinKelvin;
    const double stratFloor = StefanBoltzmann * s2 * s2;
    const double cloudOffset = 0.106 * wetWeight * steamOut * std::max(0.0, clearSky - stratFloor);
    return std::max(1.0, clearSky - cloudOffset);
}

double absorbedShortwave(double age, double albedo) {
    const DeepTime sky = deepTimeAt(age);
    const double orbit = sky.earthOrbitAxis > 0.0 ? sky.earthOrbitAxis : EarthOrbitAxis;
    return (1.0 - std::clamp(albedo, 0.0, 0.99)) * sky.luminosity /
           (16.0 * std::numbers::pi * orbit * orbit);
}

// Precompute latitude-binned ocean/land/magma surface fractions and spatial thermal context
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
        const double bin = 1.0 / double(PlanetHeatContext::AlbedoBins);
        for (size_t b = 0; b < PlanetHeatContext::AlbedoBins; ++b) {
            prof.oceanShare[b] = wet ? bin : 0.0;
            prof.landShare[b] = wet ? 0.0 : bin;
        }
        prof.magmaShare = planet.state.magmaOceanClosed ? 0.0 : 1.0;
        return prof;
    }
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const bool hasWet = planet.surfaceWater > 0.0 && planet.oceanWet.size() == n;
    const bool hasMagma = planet.magmaShare.size() == n;
    double totalArea = 0.0, magmaArea = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double a = grid.area[i];
        totalArea += a;
        const double m = hasMagma ? std::clamp(double(planet.magmaShare[i]), 0.0, 1.0)
                                  : (planet.state.magmaOceanClosed ? 0.0 : 1.0);
        magmaArea += a * m;
        const double absZ = std::clamp(std::abs(grid.centre[i].z), 0.0, 0.999999);
        const size_t bin = std::min(PlanetHeatContext::AlbedoBins - 1,
                                    size_t(absZ * double(PlanetHeatContext::AlbedoBins)));
        const bool isOcean = hasWet && planet.oceanWet[i] != 0;
        if (isOcean) prof.oceanShare[bin] += a * (1.0 - m);
        else prof.landShare[bin] += a * (1.0 - m);
    }
    if (totalArea > 0.0) {
        prof.magmaShare = std::clamp(magmaArea / totalArea, 0.0, 1.0);
        const double invA = 1.0 / totalArea;
        for (size_t b = 0; b < PlanetHeatContext::AlbedoBins; ++b) {
            prof.oceanShare[b] *= invA;
            prof.landShare[b] *= invA;
        }
    }
    return prof;
}

// Dynamic planetary Bond albedo from magma fraction (~0.10 CHILI), insolation-weighted
// ocean/land/sea-ice/snow (Budyko 1969; Sellers 1969; North 1975; Perovich et al. 2002),
// cloud cover (Donohoe & Battisti 2011; Stephens et al. 2015), and thick steam/CO₂ atmospheres
// (Kopparapu et al. 2013). Reproduces ~0.10 magma ocean, stable ~0.30 modern Earth, and ~0.63 Snowball.
double dynamicBondAlbedo(const PlanetHeatContext& prof, double surfaceKelvin,
                         double waterColumnPa, double steamVaporPa, double dryCo2Bar,
                         bool hasCondensableWater) {
    constexpr double AlbedoMagma = 0.06;
    constexpr double AlbedoOcean = 0.07;
    constexpr double AlbedoSeaIce = 0.64;
    constexpr double AlbedoLand = 0.25;
    constexpr double AlbedoSnow = 0.72;
    const double meltMagma = smooth01((surfaceKelvin - PrimordialSolidusK) / 300.0);
    const double effMagma = std::max(prof.magmaShare, meltMagma);
    // Smooth equator-to-pole contrast (~36 K cold/modern -> ~20 K warm humid; no kink at 288 K).
    const double span = std::fma(smooth01((surfaceKelvin - 270.0) / 100.0), -16.0, 36.0);
    double surfAlbedo = effMagma * AlbedoMagma;
    if ((1.0 - prof.magmaShare) > 1.0e-9 && effMagma < 1.0) {
        double solidAlbNum = 0.0;
        double insolWeightSum = 0.0;
        for (size_t b = 0; b < PlanetHeatContext::AlbedoBins; ++b) {
            const double sinLat = (double(b) + 0.5) / double(PlanetHeatContext::AlbedoBins);
            const double cosLatSq = std::max(0.0, 1.0 - sinLat * sinLat);
            // Annual-mean insolation weighting s(φ) = 1 - 0.482 P₂(sin φ) (North 1975):
            // polar ice caps receive ~0.52× mean solar flux, keeping 288 K linearly stable.
            const double insolW = 1.241 - 0.723 * sinLat * sinLat;
            const double tBin = surfaceKelvin + span * (cosLatSq - 2.0 / 3.0);
            // 10 K transition width (>2× bin spacing) models seasonal & zonal variance without
            // discrete 16-bin staircase equilibria.
            const double ice = hasCondensableWater ? smooth01((prof.freezeK - tBin) / 10.0) : 0.0;
            const double snow = hasCondensableWater ? smooth01((273.15 - tBin) / 10.0) : 0.0;
            const double oAlb = std::fma(ice, AlbedoSeaIce - AlbedoOcean, AlbedoOcean);
            const double lAlb = std::fma(snow, AlbedoSnow - AlbedoLand, AlbedoLand);
            const double binShare = prof.oceanShare[b] + prof.landShare[b];
            solidAlbNum += insolW * (prof.oceanShare[b] * oAlb + prof.landShare[b] * lAlb);
            insolWeightSum += insolW * binShare;
        }
        if (insolWeightSum > 0.0)
            surfAlbedo += (1.0 - effMagma) * (solidAlbNum / insolWeightSum);
    }
    const double wetWeight = smooth01((waterColumnPa - 1.0e3) / 9.0e3);
    const double cloudCold = smooth01((surfaceKelvin - 220.0) / 45.0);
    const double cloudHot = 1.0 - smooth01((surfaceKelvin - 360.0) / 160.0);
    const double cloudFrac = 0.54 * wetWeight * cloudCold * cloudHot;
    double alphaClear = 0.045 + 0.88 * surfAlbedo;
    const double alphaCloud = 0.32 + 0.48 * surfAlbedo;
    // Dense >5 bar dry CO₂ atmospheres raise clear-sky Rayleigh albedo toward ~0.35 without
    // darkening an underlying Snowball ice sheet (Kopparapu et al. 2013).
    const double thickCo2Weight = smooth01((dryCo2Bar - 5.0) / 35.0) * (1.0 - effMagma);
    alphaClear = std::max(alphaClear, std::fma(thickCo2Weight, 0.35 - alphaClear, alphaClear));
    // Opaque >5 bar H₂O steam atmospheres attenuate solar shortwave before it reaches the
    // surface (Kopparapu et al. 2013), yielding an atmospheric Bond albedo ~0.20 independent
    // of wet/dry seabed below while leaving <=5 bar Earth/Snowball and dry CO₂ albedos exact.
    const double thickSteamWeight = smooth01((steamVaporPa * 1.0e-5 - 5.0) / 35.0) * (1.0 - effMagma);
    const double thinAtmAlbedo = std::fma(cloudFrac, alphaCloud - alphaClear, alphaClear);
    constexpr double ThickSteamAlbedo = 0.20;
    return std::clamp(std::fma(thickSteamWeight, ThickSteamAlbedo - thinAtmAlbedo, thinAtmAlbedo), 0.08, 0.75);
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
                MantleWaterPartition mantleWater, MagmaCarbonPartition carbon, double kelvin,
                double skinKelvin, double mobileShare, double peakAnomaly) {
    const auto surface = surfacePartitionAt(column, mantleWater, carbon, kelvin);
    const auto& water = surface.water;
    // Linearize the flux balance at the solved boundary, including atmospheric horizontal
    // heat-transport conductance g_atm ∝ P^(2/3) (Showman et al. 2013; Koll & Abbot 2016) so thick
    // steam plateaus never spike surfaceThermalResponse to 1.0 (±200 K surface swings).
    const double mantle = planet.state.mantlePotentialKelvin;
    const double conduction = interiorFlux(mantle, kelvin - 1.0, lid, mobileShare)
                            - interiorFlux(mantle, kelvin + 1.0, lid, mobileShare);
    const double radiation = outgoingLongwave(surfacePartitionAt(column, mantleWater, carbon, kelvin + 1.0),
                                              kelvin + 1.0, skinKelvin)
                           - outgoingLongwave(surfacePartitionAt(column, mantleWater, carbon, kelvin - 1.0),
                                              kelvin - 1.0, skinKelvin);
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
    constexpr double StiffBoundaryK = std::lerp(PrimordialSolidusK, PrimordialLiquidusK, 0.35);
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

double innerCoreRadiusForKelvin(double coreCmbKelvin) {
    const double f = std::clamp((InnerCoreOnsetCmbK - coreCmbKelvin) / CoreFreezeSpanK, 0.0, 1.0);
    return CoreRadiusM * std::sqrt(f);
}

double coreEnthalpyJm2(double coreCmbKelvin) {
    const double rRatio = innerCoreRadiusForKelvin(coreCmbKelvin) / CoreRadiusM;
    const double liquidShare = std::max(0.0, 1.0 - rRatio * rRatio * rRatio);
    return CoreHeatCapacityJm2K * coreCmbKelvin + (CoreMassKg * CoreEffectiveLatentJkg / Area) * liquidShare;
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
    planet.state.equilibratingMeltKgM2 = mantleMeltMassKgM2(potentialK);
    const auto mantle = mantleWaterAt(planet, potentialK);
    const auto carbon = magmaCarbonAt(planet, mantle.meltKgM2);
    const auto evalInit = [&](double candidate) {
        const auto surface = surfacePartitionAt(column, mantle, carbon, candidate);
        const GasPressures p = gasPressures(surface.dry, surface.water.vaporKgM2);
        const double waterColPa = Gravity * (surface.water.vaporKgM2 + surface.water.liquidKgM2) * p.waterWeightToPartial;
        const double alb = dynamicBondAlbedo(ctx, candidate, waterColPa, p.vaporPa, p.carbonPa * 1.0e-5, hasWater);
        const double absSw = absorbedShortwave(0.0, alb);
        const double skinK = radiativeSkinKelvin(absSw);
        const double res = interiorFlux(potentialK, candidate, lid, mobileShare) + absSw
                         - outgoingLongwave(surface, candidate, skinK);
        return std::tuple{alb, skinK, res};
    };
    const double kelvin = solveSurfaceKelvin(potentialK, potentialK + 400.0, [&](double candidate) {
        return std::get<2>(evalInit(candidate));
    });
    const auto [finalAlbedo, finalSkin, unusedRes] = evalInit(kelvin);
    (void)unusedRes;
    planet.state.bondAlbedo = finalAlbedo;
    setSurface(planet, column, lid, mantle, carbon, kelvin, finalSkin, mobileShare, ctx.peakMantleAnomaly);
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

    // Separate crustal U/Th/K radiogenics (~7-8 TW on mature Earth) from depleted mantle
    // radiogenics (~12-13 TW) and couple an explicit finite core thermal reservoir (Nimmo 2015).
    const double bseRad = bseRadiogenicFlux(midAge);
    const double crustalShare = localCtx.crustalRadShare;
    const double crustalRad = bseRad * crustalShare;
    const double mantleRad = bseRad - crustalRad;

    // Advance explicit core thermal reservoir with CMB boundary-layer heat transfer.
    const double oldCoreK = planet.state.coreKelvin > 0.0 ? planet.state.coreKelvin : 5250.0;
    const double oldCoreE = coreEnthalpyJm2(oldCoreK);
    const double oldIcR = innerCoreRadiusForKelvin(oldCoreK);
    double cmbFlux = cmbHeatFluxSurfaceWm2(oldCoreK, oldPotential);
    double newCoreK = oldCoreK;
    if (seconds > 0.0 && std::abs(cmbFlux) > 0.0) {
        // Trapezoidal predictor-corrector keeps core cooling unconditionally stable across large steps.
        const double predCoreK = solveCoreKelvin(oldCoreE - cmbFlux * seconds);
        const double cmbPred = cmbHeatFluxSurfaceWm2(predCoreK, oldPotential);
        const double avgCmb = 0.5 * (cmbFlux + cmbPred);
        newCoreK = solveCoreKelvin(oldCoreE - avgCmb * seconds);
        cmbFlux = (oldCoreE - coreEnthalpyJm2(newCoreK)) / seconds;
    }
    const double newIcR = innerCoreRadiusForKelvin(newCoreK);
    const double dIcMassKgS = seconds > 0.0
        ? CoreMassKg * std::max(0.0, (newIcR * newIcR * newIcR - oldIcR * oldIcR * oldIcR)
                                     / (CoreRadiusM * CoreRadiusM * CoreRadiusM)) / seconds
        : 0.0;

    const double totalInteriorSource = bseRad + cmbFlux;
    const double drivingEnergy = oldMantleE + seconds * (mantleRad + cmbFlux - planet.state.magmaExtractionFlux);
    const double drivingTemperature = lookupMantle(drivingEnergy, &MantleKnot::enthalpy, &MantleKnot::kelvin);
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
    const auto stateAt = [&](double kelvin) {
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
        const GasPressures p = gasPressures(surface.dry, surface.water.vaporKgM2);
        const double waterColPa = Gravity * (surface.water.vaporKgM2 + surface.water.liquidKgM2) * p.waterWeightToPartial;
        const double albedo = dynamicBondAlbedo(localCtx, kelvin, waterColPa, p.vaporPa, p.carbonPa * 1.0e-5, hasWater);
        const double absorbed = absorbedShortwave(midAge, albedo);
        const double skinK = radiativeSkinKelvin(absorbed);
        const double outgoing = outgoingLongwave(surface, kelvin, skinK);
        const double dissolvedAndTrapped = surface.water.dissolvedKgM2 + mantle.isolatedKgM2 + mantle.trappedKgM2;
        const double energy = atmosphereEnthalpy(column, surface.dry, surface.water.vaporKgM2,
                                                 surface.water.liquidKgM2, dissolvedAndTrapped, kelvin);
        return Exchange{potential, conductive, absorbed, albedo, skinK, outgoing, mantle, carbon,
                        conductive + crustalRad + advected + absorbed - outgoing - (energy - oldSurfaceE) / seconds};
    };

    const double maxSkinK = radiativeSkinKelvin(absorbedShortwave(midAge, 0.08));
    const double maxBracketK = std::max({planet.surfaceKelvin, oldPotential, maxSkinK * 2.0}) + 600.0;
    const double kelvin = solveSurfaceKelvin(planet.surfaceKelvin, maxBracketK,
                                             [&](double candidate) { return stateAt(candidate).residual; });
    const auto exchange = stateAt(kelvin);
    planet.state.mantlePotentialKelvin = exchange.potential;
    planet.state.bondAlbedo = exchange.albedo;
    planet.state.coreKelvin = newCoreK;
    planet.state.innerCoreRadiusM = newIcR;
    planet.state.cmbHeatFlux = cmbFlux;
    planet.state.magneticFieldMicroT = geodynamoFieldMicroT(newCoreK, cmbFlux, newIcR, dIcMassKgS);
    planet.state.mantleHeatFlux = exchange.conductive + crustalRad + advected;
    setSurface(planet, column, lid, exchange.mantle, exchange.carbon, kelvin, exchange.skinKelvin,
               mobileShare, localCtx.peakMantleAnomaly);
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
