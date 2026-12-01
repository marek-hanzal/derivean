// Coupled mantle and surface energy solve (480 lines). Both sides of the
// thermal boundary share one conductive flux and one volatile partition.
#include "sphere/fn/PlanetHeat.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "hydrology/constant/Water.hpp"
#include "sphere/constant/Mantle.hpp"
#include "sphere/fn/CarbonChemistry.hpp"
#include "sphere/fn/LidConductance.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/MantleWater.hpp"
#include "sphere/fn/PlanetCarbon.hpp"
#include "sphere/fn/PlanetRadiation.hpp"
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
        const double density = z < 410'000.0 ? 3380.0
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
    // Forte 2004; Turcotte & Schubert 2014, §6.21; Korenaga 2013), yielding
    // Ra ~ 1.3e7, boundary layer ~61 km, and ~38 TW present mantle heat flow.
    static const double referenceLogViscosity = exact::log(1.5e21);
    return referenceLogViscosity + (240'000.0 / 8.314462618) * (invT - 1.0 / ReferenceMantleKelvin);
}

double shallowLiquidConvectionWeight(double potentialKelvin) {
    // Mass-weighted melt fraction of the shallow upper-mantle lithosphere/asthenosphere
    // shell (0..242 km, bins 0..1; Dziewonski & Anderson 1981). Rheological lock-up
    // occurs at phi_c = 0.35 (Tp ~ 1821 K; Monteux et al. 2016, §2.1), extending
    // solid-state Archean convection through the ~1800 K early-Earth window
    // (Herzberg et al. 2010; Korenaga 2013) without premature conductive lid strangling.
    constexpr size_t ShallowMantleBins = 2;
    double mass = 0.0, meltMass = 0.0;
    for (size_t i = 0; i < ShallowMantleBins; ++i) {
        const auto& bin = MantleBins[i];
        const double f = std::clamp((potentialKelvin - bin.solidus) / (bin.liquidus - bin.solidus), 0.0, 1.0);
        mass += bin.mass;
        meltMass += bin.mass * f;
    }
    const double melt = meltMass / mass;
    return std::clamp((melt - 0.35) / 0.15, 0.0, 1.0);
}

double mantleNusselt(double deltaK, double logViscosity) {
    constexpr double RayleighFactor = SilicateDensity * Gravity * SilicateExpansion
        * MantleShellDepthM * MantleShellDepthM * MantleShellDepthM / Diffusivity;
    const double rayleigh = RayleighFactor * std::max(0.0, deltaK) / exact::exp(logViscosity);
    // Mobile-lid boundary-layer scaling Nu = 0.20 Ra^(1/3) (Turcotte & Schubert 2014, §6.21).
    return std::max(1.0, 0.20 * exact::cbrt(rayleigh));
}

double interiorFlux(double potentialKelvin, double surfaceKelvin, const LidConductance& lid) {
    const double boundary = mantleBoundaryDepth(potentialKelvin, surfaceKelvin);
    // Conductive lid and convective TBL use the thicker controlling layer within each column,
    // combined in parallel across the sphere. See the thermal resistance entry in credits/planet.md.
    return SilicateConductivity * (potentialKelvin - surfaceKelvin) * lid.inverseMetres(boundary);
}

struct SurfaceColumn {
    DryGasColumn dry;
    WaterEnergyCurve latent;
    double waterKgM2;
    double fixedHeatCapacity;
    bool magmaOceanOpen;
};

struct SurfacePartition {
    WaterPartition water;
    DryGasColumn dry;
    double mantleCarbonKgM2{};
};

constexpr double WaterHeatCapacity = 3000.0; // J/(kg K), effective column sensible heat
constexpr double DryHeatCapacity = 1000.0;   // J/(kg K), shared sensible baseline for gases and mobile carbon

DryGasColumn dryGases(const SpherePlanet& planet) {
    return {planet.state.co2Bar * Bar, planet.state.oxygenBar * Bar};
}

SurfaceColumn surfaceColumn(const SpherePlanet& planet) {
    const DryGasColumn dry = dryGases(planet);
    const double dryMass = gasPressures(dry, 0.0).totalPa / Gravity;
    // Dissolution transfers carbon within the surface reservoir. Include
    // the same sensible enthalpy in both phases across the split chemistry solve.
    const double dissolvedCarbonMass = planet.carbon.dissolvedMol * CarbonDioxideMolarKg / Area;
    const double bound = planet.ledger.boundWater * WaterToColumnMass;
    const double isolated = (planet.ledger.slabWater + planet.ledger.magmaticWater + planet.ledger.escapedWater) * WaterToColumnMass;
    // Water held in the crust still shares the effective sensible heat of
    // the surface reservoir, but does not supply its gas or liquid phases.
    return {dry, waterEnergyCurve(dry), planet.ledger.waterInventory * WaterToColumnMass - bound - isolated,
            DryHeatCapacity * (dryMass + dissolvedCarbonMass) + WaterHeatCapacity * bound,
            !planet.state.magmaOceanClosed};
}

double atmosphereEnthalpy(const SurfaceColumn& column, DryGasColumn dry, double vapor, double liquid, double kelvin) {
    // Effective sensible heat of the active reservoirs, plus the integrated
    // temperature-dependent latent heat of steam. Sealed mantle water is not heated here.
    const double carbonChange = (dry.carbonWeightPa - column.dry.carbonWeightPa) / Gravity;
    const double capacity = column.fixedHeatCapacity + DryHeatCapacity * carbonChange
                          + WaterHeatCapacity * (vapor + liquid);
    const double latent = carbonChange != 0.0 ? waterLatentJm2(waterEnergyCurve(dry), vapor)
                                             : waterLatentJm2(column.latent, vapor);
    return capacity * kelvin + latent;
}

SurfacePartition surfacePartitionAt(const SurfaceColumn& column, MantleWaterPartition mantle,
                                    MagmaCarbonPartition carbon, double kelvin) {
    const double capacity = column.magmaOceanOpen ? dissolvedWaterCapacity(mantle.meltKgM2) : 0.0;
    const double available = column.waterKgM2 - mantle.trappedKgM2 - mantle.isolatedKgM2;
    if (carbon.mobileKgM2 <= 0.0)
        return {partitionWater(column.dry, kelvin, available, capacity), column.dry};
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
    // Pair all-sky Bond albedo (0.30) with temperate cloud longwave greenhouse trapping
    // (~16.6 W/m² net clear-sky-to-all-sky offset at 288 K / 400 ppm; Stephens et al.
    // 2012; Loeb et al. 2018, credits/planet.md), tapering smoothly to zero in dry/frozen
    // (<245 K) and hot steam (>440 K) regimes while keeping OLR strictly monotonic in T.
    constexpr double CloudLongwaveW = 16.6;
    const auto smooth = [](double x) {
        const double t = std::clamp(x, 0.0, 1.0);
        return t * t * (3.0 - 2.0 * t);
    };
    const double wetWeight = smooth((waterColumnPa - 1.0e3) / 9.0e3);
    const double warmUp = smooth((kelvin - 245.0) / 20.0);
    const double steamOut = 1.0 - smooth((kelvin - 360.0) / 80.0);
    const double cloudOffset = CloudLongwaveW * wetWeight * warmUp * steamOut;
    return std::max(1.0, clearSky - cloudOffset);
}

double absorbedShortwave(double age, double albedo) {
    return (1.0 - std::clamp(albedo, 0.0, 0.99)) * deepTimeAt(age).luminosity /
           (16.0 * std::numbers::pi * EarthOrbitAxis * EarthOrbitAxis);
}

double radiogenicFlux(double age) {
    // Bulk Silicate Earth 4-isotope radiogenic production (~20 TW = 0.039 W/m² at
    // 4.6 Gyr, since the bulk thermal column owns total surface conductive loss
    // without a separate crustal heat layer; Turcotte & Schubert 2014, Table 4.2;
    // Jaupart et al. 2015) plus ~10 TW (0.020 W/m²) CMB cooling (Nimmo 2015, §8.02.4).
    const double rad = 0.039 * radiogenicHeatAt(age);
    const double cmb = 0.020 * exact::exp((4.6e9 - std::max(0.0, age)) / 12.0e9);
    return rad + cmb;
}

template<class Residual>
double solveTemperature(double lo, double hi, Residual residual) {
    if (hi - lo <= 1.0e-9) return std::midpoint(lo, hi);
    double fLo = residual(lo);
    double fHi = residual(hi);
    if (fLo <= 0.0) return lo;
    if (fHi >= 0.0) return hi;
    // Safeguarded Illinois (modified regula falsi) + bisection guarantees
    // superlinear convergence on smooth intervals and unconditional bracket
    // halving on non-smooth phase transitions (Dowell & Jarratt 1971).
    int stagnant = 0;
    int lastSide = 0;
    for (int i = 0; i < 60 && hi - lo > 1.0e-12; ++i) {
        double mid;
        const double denom = fLo - fHi;
        if (stagnant < 2 && denom > 0.0) {
            const double secant = lo + (hi - lo) * (fLo / denom);
            const double margin = 1.0e-3 * (hi - lo);
            if (secant > lo + margin && secant < hi - margin) mid = secant;
            else mid = std::midpoint(lo, hi);
        } else {
            mid = std::midpoint(lo, hi);
            stagnant = 0;
        }
        const double fMid = residual(mid);
        if (fMid == 0.0) return mid;
        const double prevSpan = hi - lo;
        if (fMid > 0.0) {
            lo = mid;
            fLo = fMid;
            if (lastSide == 1) fHi *= 0.5;
            lastSide = 1;
        } else {
            hi = mid;
            fHi = fMid;
            if (lastSide == -1) fLo *= 0.5;
            lastSide = -1;
        }
        if ((hi - lo) > 0.5 * prevSpan) ++stagnant;
        else stagnant = 0;
    }
    return std::midpoint(lo, hi);
}

template<class Residual>
double solveSurfaceKelvin(double previous, double maxKelvin, Residual residual) {
    constexpr double MinKelvin = 100.0;
    double near = std::clamp(previous, MinKelvin, maxKelvin);
    const double start = residual(near);
    const double direction = start > 0.0 ? 1.0 : -1.0;
    if (start == 0.0) return near;

    // The atmosphere can have multiple equilibria. Follow the direction of
    // the current heat imbalance to the first stable branch it reaches.
    for (;;) {
        const double spacing = near < 700.0 ? 5.0 : 0.05 * near;
        const double far = std::clamp(near + direction * spacing, MinKelvin, maxKelvin);
        if (far == near) return near;
        if (direction * residual(far) <= 0.0)
            return solveTemperature(std::min(near, far), std::max(near, far), residual);
        near = far;
    }
}

void setSurface(SpherePlanet& planet, const SurfaceColumn& column, const LidConductance& lid,
                MantleWaterPartition mantleWater, MagmaCarbonPartition carbon, double kelvin, double skinKelvin) {
    const auto surface = surfacePartitionAt(column, mantleWater, carbon, kelvin);
    const auto& water = surface.water;
    // Linearize the flux balance at the solved boundary. A small local
    // mantle anomaly changes the lower-side gradient at the same viscosity.
    const double mantle = planet.state.mantlePotentialKelvin;
    const double conduction = interiorFlux(mantle, kelvin - 1.0, lid) - interiorFlux(mantle, kelvin + 1.0, lid);
    const double radiation = outgoingLongwave(surfacePartitionAt(column, mantleWater, carbon, kelvin + 1.0),
                                              kelvin + 1.0, skinKelvin)
                           - outgoingLongwave(surfacePartitionAt(column, mantleWater, carbon, kelvin - 1.0),
                                              kelvin - 1.0, skinKelvin);
    planet.state.surfaceThermalResponse = conduction > 0.0 ? conduction / (conduction + std::max(0.0, radiation)) : 0.0;
    planet.surfaceKelvin = kelvin;
    planet.state.equilibratingMeltKgM2 = mantleWater.meltKgM2;
    planet.ledger.dissolvedWater = (water.dissolvedKgM2 + mantleWater.isolatedKgM2) / WaterToColumnMass;
    planet.ledger.trappedWater = mantleWater.trappedKgM2 / WaterToColumnMass;
    planet.surfaceWater = water.liquidKgM2 / WaterToColumnMass;
    if (carbon.mobileKgM2 > 0.0)
        commitMagmaCarbon(planet, surface.dry.carbonWeightPa / Gravity, surface.mantleCarbonKgM2);
    if (!planet.state.magmaOceanClosed && !planet.mantle.temp.empty()) {
        // Require both a stiff surface column and the shallow mantle shell
        // crossing below the rheological critical melt fraction (Monteux et al. 2016).
        const double peak = *std::max_element(planet.mantle.temp.begin(), planet.mantle.temp.end());
        constexpr double stiffBoundary = std::lerp(PrimordialSolidusK, PrimordialLiquidusK, 0.4);
        planet.state.magmaOceanClosed = shallowLiquidConvectionWeight(mantle) <= 0.0
            && kelvin + planet.state.surfaceThermalResponse * peak <= stiffBoundary;
    }
    if (planet.state.magmaOceanClosed) planet.carbon.equilibratingMol = 0.0;
}

} // namespace

double mantleBoundaryDepth(double potentialKelvin, double surfaceKelvin) {
    const double deltaK = potentialKelvin - surfaceKelvin;
    const double transition = shallowLiquidConvectionWeight(potentialKelvin);
    // Suspension viscosity stays liquid-like above the rheological critical melt fraction
    // and jumps steeply (but smoothly, with finite slope at lock-up) toward solid-state
    // creep as melt approaches φ_c = 0.35 (Monteux et al. 2016, §2.1; Lebrun et al. 2013, Eq. 21).
    const double complement = 1.0 - transition;
    const double c2 = complement * complement;
    const double c4 = c2 * c2;
    const double liquidEase = 1.0 - c4 * c4;
    const double logViscosity = std::lerp(mantleSolidLogViscosity(potentialKelvin), 0.0, liquidEase);
    return MantleShellDepthM / mantleNusselt(deltaK, logViscosity);
}

double mantleConvectionSpeed(double potentialKelvin, double surfaceKelvin) {
    // Solid-framework motion drives the geological field. The same shallow
    // melt transition that increases heat transport limits this coupling.
    const double solidWeight = 1.0 - shallowLiquidConvectionWeight(potentialKelvin);
    if (solidWeight <= 0.0) return 0.0;
    // The mobile-lid U ∝ Ra^(2/3) scaling is equivalent to Nu² in the
    // convecting branch (Foley & Bercovici 2014, credits/planet.md).
    constexpr double ReferenceSurfaceKelvin = 288.0;
    static const double referenceNu = mantleNusselt(ReferenceMantleKelvin - ReferenceSurfaceKelvin,
                                                   mantleSolidLogViscosity(ReferenceMantleKelvin));
    const double nu = mantleNusselt(potentialKelvin - surfaceKelvin, mantleSolidLogViscosity(potentialKelvin));
    return solidWeight * ReferenceMantleSpeedMPerYear * (nu * nu - 1.0) / (referenceNu * referenceNu - 1.0);
}

double mantleSolidViscosityRatio(double potentialKelvin) {
    return exact::exp(mantleSolidLogViscosity(potentialKelvin) - mantleSolidLogViscosity(ReferenceMantleKelvin));
}

double mantleEnthalpyJm2(double potentialKelvin) {
    return lookupMantle(potentialKelvin, &MantleKnot::kelvin, &MantleKnot::enthalpy);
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
    return atmosphereEnthalpy(column, column.dry, vaporWaterVolume(planet) * WaterToColumnMass,
                              planet.surfaceWater * WaterToColumnMass, planet.surfaceKelvin);
}

void updateSurfaceBoilingPoint(SpherePlanet& planet) {
    planet.state.surfacePressurePa = gasPressures(dryGases(planet), vaporWaterVolume(planet) * WaterToColumnMass).totalPa;
    planet.state.boilingKelvin = boilingPointK(planet.state.surfacePressurePa);
}

void initializePlanetHeat(SpherePlanet& planet) {
    const SurfaceColumn column = surfaceColumn(planet);
    const LidConductance lid = lidConductance(planet);
    const double absorbed = absorbedShortwave(0.0, planet.state.bondAlbedo);
    const double skinKelvin = radiativeSkinKelvin(absorbed);
    const double potentialK = planet.state.mantlePotentialKelvin;
    planet.state.equilibratingMeltKgM2 = mantleMeltMassKgM2(potentialK);
    const auto mantle = mantleWaterAt(planet, potentialK);
    const auto carbon = magmaCarbonAt(planet, mantle.meltKgM2);
    const double kelvin = solveSurfaceKelvin(potentialK, potentialK + 400.0, [&](double candidate) {
        const auto surface = surfacePartitionAt(column, mantle, carbon, candidate);
        return interiorFlux(potentialK, candidate, lid) + absorbed - outgoingLongwave(surface, candidate, skinKelvin);
    });
    setSurface(planet, column, lid, mantle, carbon, kelvin, skinKelvin);
    planet.state.mantleHeatFlux = interiorFlux(potentialK, kelvin, lid);
    updateSurfaceBoilingPoint(planet);
}

PlanetHeatFlux stepPlanetHeat(SpherePlanet& planet, double midAge, double seconds, const LidConductance& lid) {
    const SurfaceColumn column = surfaceColumn(planet);
    const double oldSurfaceE = atmosphereEnthalpy(column, column.dry, vaporWaterVolume(planet) * WaterToColumnMass,
                                                 planet.surfaceWater * WaterToColumnMass, planet.surfaceKelvin);
    const double oldPotential = planet.state.mantlePotentialKelvin;
    const double oldMantleE = mantleEnthalpyJm2(oldPotential);
    const double absorbed = absorbedShortwave(midAge, planet.state.bondAlbedo);
    const double skinKelvin = radiativeSkinKelvin(absorbed);
    const double source = radiogenicFlux(midAge);
    const double drivingEnergy = oldMantleE + seconds * (source - planet.state.magmaExtractionFlux);
    const double drivingTemperature = lookupMantle(drivingEnergy, &MantleKnot::enthalpy, &MantleKnot::kelvin);
    const double advected = planet.state.heatPipeFlux;
    struct Exchange {
        double potential;
        double conductive;
        double outgoing;
        MantleWaterPartition mantle;
        MagmaCarbonPartition carbon;
        double residual;
    };
    const auto stateAt = [&](double kelvin) {
        // Conduction moves the heated mantle toward the surface temperature.
        // The thermal solution sets both that flux and the active melt mass
        // used for the volatile partition at this same candidate surface.
        const double potential = solveTemperature(std::min(kelvin, drivingTemperature),
                                                   std::max(kelvin, drivingTemperature),
            [&](double t) { return drivingEnergy - mantleEnthalpyJm2(t) - seconds * interiorFlux(t, kelvin, lid); });
        const double conductive = (drivingEnergy - mantleEnthalpyJm2(potential)) / seconds;
        const auto mantle = mantleWaterAt(planet, potential);
        const auto carbon = magmaCarbonAt(planet, mantle.meltKgM2);
        const auto surface = surfacePartitionAt(column, mantle, carbon, kelvin);
        const double outgoing = outgoingLongwave(surface, kelvin, skinKelvin);
        const double energy = atmosphereEnthalpy(column, surface.dry, surface.water.vaporKgM2, surface.water.liquidKgM2, kelvin);
        return Exchange{potential, conductive, outgoing, mantle, carbon,
                        conductive + advected + absorbed - outgoing - (energy - oldSurfaceE) / seconds};
    };

    const double maxBracketK = std::max({planet.surfaceKelvin, oldPotential, skinKelvin * 1.6}) + 600.0;
    const double kelvin = solveSurfaceKelvin(planet.surfaceKelvin, maxBracketK,
                                            [&](double candidate) { return stateAt(candidate).residual; });
    const auto exchange = stateAt(kelvin);
    planet.state.mantlePotentialKelvin = exchange.potential;
    planet.state.mantleHeatFlux = exchange.conductive + advected;
    setSurface(planet, column, lid, exchange.mantle, exchange.carbon, kelvin, skinKelvin);
    // Moist / runaway greenhouse hydrogen escape on solidified planets (Hunten 1973;
    // Kasting 1988, credits/planet.md). Above the stratospheric cold-trap breakdown
    // (~335-380 K), upper-atmosphere H2O photolyzes and escapes at the diffusion/XUV-limited
    // rate (~1 Earth ocean per ~50 Myr at 100% steam), carrying its enthalpy to space.
    double outgoingFlux = exchange.outgoing;
    if (planet.state.magmaOceanClosed && kelvin > 335.0 && seconds > 0.0) {
        const double vaporM3 = vaporWaterVolume(planet);
        if (vaporM3 > 0.0) {
            const double vaporKgM2 = vaporM3 * WaterToColumnMass;
            const auto pressures = gasPressures(dryGases(planet), vaporKgM2);
            const double vaporMixing = pressures.totalPa > 0.0 ? pressures.vaporPa / pressures.totalPa : 0.0;
            const double coldTrapOpen = std::clamp((kelvin - 335.0) / 45.0, 0.0, 1.0);
            constexpr double MaxEscapeKgM2s = 1.8e-9; // ~1 Earth ocean per 50 Myr at full steam
            const double lostKgM2 = std::min(vaporKgM2, MaxEscapeKgM2s * coldTrapOpen * vaporMixing * seconds);
            if (lostKgM2 > 0.0) {
                const double energyBefore = surfaceEnthalpyJm2(planet);
                planet.ledger.escapedWater += lostKgM2 / WaterToColumnMass;
                const double energyAfter = surfaceEnthalpyJm2(planet);
                outgoingFlux += (energyBefore - energyAfter) / seconds;
            }
        }
    }
    updateSurfaceBoilingPoint(planet);
    return {absorbed, outgoingFlux, planet.state.mantleHeatFlux, source, exchange.conductive,
            mantleBoundaryDepth(exchange.potential, kelvin)};
}

} // namespace derivean::sim
