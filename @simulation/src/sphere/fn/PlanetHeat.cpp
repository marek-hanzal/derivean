// Coupled core, mantle and surface energy solve (695 lines). Core cooling,
// inner-core crystallization, crustal/mantle radiogenics, physical SW+cloud radiation,
// and Hunten/XUV H escape with stoichiometric O₂ share one conserved solver.
#include "sphere/fn/PlanetHeat.hpp"

#include "astronomy/constant/DeepTime.hpp"
#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/RootFind.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "radiation/fn/PlanetClouds.hpp"
#include "radiation/fn/PlanetRadiation.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "mantle/fn/CoreHeat.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/MantleWater.hpp"
#include "carbon/fn/CarbonChemistry.hpp"
#include "mantle/fn/CoreHeat.hpp"
#include "rheology/fn/LidConductance.hpp"
#include "sphere/fn/PlanetWater.hpp"
#include "carbon/fn/Carbon.hpp"
#include "sphere/fn/PlanetWater.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <tuple>

namespace derivean::sim {
namespace {

constexpr double Area = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
constexpr double Bar = 1e5;
constexpr double WaterToColumnMass = physics::LiquidEquivalentDensity / Area;
constexpr double TripleKelvin = radiation::WaterTripleKelvin;
constexpr double IceHeatCapacity = 2100.0;    // J/(kg K)
constexpr double VaporHeatCapacity = 2000.0;  // J/(kg K)
constexpr double DryHeatCapacity = 1000.0;    // J/(kg K), N₂/CO₂/O₂ sensible heat

double smooth01(double x) {
    const double t = std::clamp(x, 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

double interiorFlux(double potentialKelvin, double surfaceKelvin, const rheology::LidConductance& lid, double mobileShare) {
    const double boundary = mantle::mantleBoundaryDepth(potentialKelvin, surfaceKelvin, mobileShare);
    // Conductive lid and convective TBL use the thicker controlling layer within each column,
    // combined in parallel across the sphere. See the thermal resistance entry in credits/planet.md.
    return mantle::SilicateConductivity * (potentialKelvin - surfaceKelvin) * lid.inverseMetres(boundary);
}

// Surface geodynamo dipole intensity (µT) from convective buoyancy power
// (Christensen & Aubert 2006; Nimmo 2015, Treatise on Geophysics Vol. 8, Ch. 8.02,
// Table 3 & Eqs. 32, 50–60). Combines superadiabatic thermal Carnot work, inner-core
// latent Carnot work, and compositional gravitational energy release (Carnot efficiency 1).
double geodynamoFieldMicroT(double coreCmbK, double qCmbSurfaceWm2, double innerCoreRadiusM, double dInnerCoreMassKgS) {
    if (innerCoreRadiusM >= 0.98 * mantle::CoreRadiusM || qCmbSurfaceWm2 <= 0.0) return 0.0;
    constexpr double CoreAdiabatScaleM = 6.34e6;        // Nimmo (2015) / Barnes et al. (2020) Table 10
    constexpr double CoreLatentHeatJkg = 750.0e3;       // J/kg, Nimmo (2015) Table 3
    constexpr double CompositionalDensityJump = 600.0;  // kg/m³, ICB light-element jump, Nimmo (2015) Table 3
    constexpr double GravitationalConstant = 6.67430e-11; // m³/(kg s²), CODATA 2018
    const double rc = mantle::CoreRadiusM;
    const double ric = std::clamp(innerCoreRadiusM, 0.0, rc);
    const double rc2 = rc * rc, ric2 = ric * ric;
    const double rc3 = rc2 * rc, ric3 = ric2 * ric;
    const double rc5 = rc3 * rc2, ric5 = ric3 * ric2;
    const double meanR2 = rc3 > ric3 ? 0.6 * (rc5 - ric5) / (rc3 - ric3) : rc2;
    const double invAdiabat2 = 1.0 / (CoreAdiabatScaleM * CoreAdiabatScaleM);
    const double qCmbWatts = qCmbSurfaceWm2 * Area;
    // Adiabatic heat flow down the outer-core adiabat (~10 TW at 4000 K; Pozzo et al. 2012; Nimmo 2015 Table 3).
    const double qAdiabatWatts = 10.0e12 * (coreCmbK / 4000.0);
    // Thermal secular-cooling Carnot efficiency across outer core (Nimmo 2015 Eq. 54):
    // eta_th = 1 - T_cmb / T_mean = 1 - exp(-(r_c^2 - <r^2>) / D_T^2) (~0.10 for present Earth).
    const double thermalCarnot = -core::exact::expm1(-std::max(0.0, rc2 - meanR2) * invAdiabat2);
    const double thermalPower = thermalCarnot * std::max(0.0, qCmbWatts - qAdiabatWatts);
    // Inner-core freezing: latent Carnot efficiency (T_icb - T_cmb)/T_icb (Nimmo 2015 Eq. 55)
    // plus direct compositional gravitational energy release (Nimmo 2015 Eqs. 32 & 58, efficiency = 1).
    const double latentCarnot = -core::exact::expm1(-std::max(0.0, rc2 - ric2) * invAdiabat2);
    const double gravEnergyPerKg = (2.0 * std::numbers::pi / 3.0) * GravitationalConstant
        * CompositionalDensityJump * std::max(0.0, meanR2 - ric2);
    const double icPower = std::max(0.0, dInnerCoreMassKgS) * (gravEnergyPerKg + latentCarnot * CoreLatentHeatJkg);
    const double totalPower = thermalPower + icPower;
    if (!(totalPower > 0.0)) return 0.0;
    // Present Earth reference (~1.0 TW core buoyancy/dissipation power -> ~35 µT surface dipole;
    // Christensen & Aubert 2006; Nimmo 2015 Table 3).
    const double shellFactor = std::clamp(1.0 - ric / rc, 0.0, 1.0);
    return 35.0 * core::exact::cbrt(totalPower / 1.0e12) * std::sqrt(shellFactor);
}

// Thermodynamically exact specific enthalpy of water phases referenced to liquid at TripleKelvin (273.16 K):
//   - Vapor / supercritical steam: h_vap(T) = L_v(273.16) + c_p_vap * (T - 273.16)
//   - Liquid (T >= 273.16 K):      h_liq(T) = h_vap(T) - L_v(T)  -> exact L_v(T) jump & C⁰ at T_crit (L_v = 0)!
//   - Ice (T < 273.16 K):          h_ice(T) = -L_f + c_p_ice * (T - 273.16) with smooth 2 K melt ramp [271.16, 273.16].
double vaporSpecificEnthalpyJkg(double kelvin) {
    static const double lvTriple = radiation::waterVaporisationHeat(TripleKelvin);
    return lvTriple + VaporHeatCapacity * (kelvin - TripleKelvin);
}

double condensedWaterSpecificEnthalpyJkg(double kelvin) {
    if (kelvin >= TripleKelvin) {
        return vaporSpecificEnthalpyJkg(kelvin) - radiation::waterVaporisationHeat(kelvin);
    }
    const double meltW = smooth01((kelvin - (TripleKelvin - 2.0)) / 2.0);
    const double hIce = -radiation::IceFusionJkg + IceHeatCapacity * (kelvin - TripleKelvin);
    const double hLiq = 4184.0 * (kelvin - TripleKelvin);
    return std::lerp(hIce, hLiq, meltW);
}

struct SurfaceColumn {
    radiation::DryGasColumn dry;
    double waterKgM2;
    double dissolvedCarbonKgM2;
    double interiorCondensedKgM2; // bound + slab + magmatic + ice-sheet water sharing condensed enthalpy baseline
    bool magmaOceanOpen;
};

struct SurfacePartition {
    radiation::WaterPartition water;
    radiation::DryGasColumn dry;
    double mantleCarbonKgM2{};
};

radiation::DryGasColumn dryGases(const planet::Planet& planet) {
    return {planet.state.co2Bar * Bar, planet.state.oxygenBar * Bar};
}

SurfaceColumn surfaceColumn(const planet::Planet& planet) {
    const radiation::DryGasColumn dry = dryGases(planet);
    const double dissolvedCarbonMass = planet.carbon.dissolvedMol * carbon::CarbonDioxideMolarKg / Area;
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
double atmosphereEnthalpy(const SurfaceColumn& column, radiation::DryGasColumn dry,
                          double vaporKgM2, double liquidKgM2,
                          double dissolvedAndTrappedKgM2, double surfaceKelvin) {
    const double dryTotalMass = std::max(0.0, radiation::gasPressures(dry, 0.0).totalPa / physics::Gravity + column.dissolvedCarbonKgM2);
    const double dryEnthalpy = DryHeatCapacity * dryTotalMass * surfaceKelvin;
    const double condensedKgM2 = liquidKgM2 + column.interiorCondensedKgM2 + std::max(0.0, dissolvedAndTrappedKgM2);
    const double waterEnthalpy = vaporKgM2 * vaporSpecificEnthalpyJkg(surfaceKelvin)
                               + condensedKgM2 * condensedWaterSpecificEnthalpyJkg(surfaceKelvin);
    return dryEnthalpy + waterEnthalpy;
}

SurfacePartition surfacePartitionAt(const SurfaceColumn& column, mantle::MantleWaterPartition mantle,
                                    carbon::MagmaCarbonPartition carbon, double kelvin) {
    const double capacity = column.magmaOceanOpen ? mantle::dissolvedWaterCapacity(mantle.meltKgM2) : 0.0;
    const double heldInMantle = mantle.trappedKgM2 + mantle.isolatedKgM2;
    const double rawAvailable = column.waterKgM2 - heldInMantle;
    const double available = rawAvailable > 1.0e-12 * heldInMantle ? rawAvailable : 0.0;
    if (carbon.mobileKgM2 <= 0.0)
        return {radiation::partitionWater(column.dry, kelvin, available, capacity), column.dry, 0.0};
    const auto phase = radiation::partitionMagmaVolatiles(column.dry.oxygenWeightPa, kelvin, available, capacity,
                                                          carbon.mobileKgM2, carbon.solubilityPerPa);
    return {phase.water, {phase.carbonGasKgM2 * physics::Gravity, column.dry.oxygenWeightPa},
            phase.carbonRockKgM2 * carbon.liquidShare};
}

double incidentShortwaveWm2(double age) {
    const astronomy::DeepTime sky = astronomy::deepTimeAt(age);
    const double orbit = sky.earthOrbitAxis > 0.0 ? sky.earthOrbitAxis : astronomy::EarthOrbitAxis;
    return sky.luminosity / (16.0 * std::numbers::pi * orbit * orbit);
}

double absorbedShortwave(double age, double albedo) {
    return (1.0 - std::clamp(albedo, 0.0, 0.99)) * incidentShortwaveWm2(age);
}

// Precompute latitude-binned ocean/basalt/felsic/magma surface fractions and spatial thermal context
// from committed geometry (strictly seek-deterministic: never reads derived climate fields).
radiation::HeatContext buildHeatContext(const planet::Planet& planet) {
    radiation::HeatContext prof;
    prof.freezeK = std::clamp(273.15 - 0.054 * std::max(0.0, planet.ocean.salinity), 252.0, 273.15);
    prof.mobileLidShare = mobileLidShareFor(planet);
    prof.peakMantleAnomaly = planet.mantle.temp.empty()
        ? 0.0
        : double(*std::max_element(planet.mantle.temp.begin(), planet.mantle.temp.end()));
    if (!planet.crust.felsic.empty()) {
        double felsicM3 = 0.0;
        for (double v : planet.crust.felsic) felsicM3 += v;
        if (planet.crust.sediment.size() == planet.crust.felsic.size()) {
            for (double v : planet.crust.sediment) felsicM3 += v;
        }
        constexpr double ReferenceContinentalFelsicM3 = 7.0e18; // ~35 km x 40% Earth surface
        prof.crustalRadShare = 0.38 * std::clamp(felsicM3 / ReferenceContinentalFelsicM3, 0.0, 1.0);
    } else {
        prof.crustalRadShare = 0.38 * std::clamp(planet.state.felsicMaturity, 0.0, 1.0);
    }
    const bool hasGrid = planet.grid && !planet.topography.elevation.empty() && planet.topography.elevation.size() == size_t(planet.grid->cells);
    if (!hasGrid) {
        const bool wet = planet.ocean.surfaceWater > 0.0 || planet.ledger.iceSheetWater > 0.0;
        const double m = planet.state.magmaOceanClosed ? 0.0 : 1.0;
        const double bin = 1.0 / double(radiation::HeatContext::AlbedoBins);
        const double solidBin = (1.0 - m) * bin;
        for (size_t b = 0; b < radiation::HeatContext::AlbedoBins; ++b) {
            prof.oceanShare[b] = wet ? solidBin : 0.0;
            prof.basaltShare[b] = wet ? 0.0 : solidBin;
            prof.felsicShare[b] = 0.0;
            prof.magmaShare[b] = m * bin;
        }
        return prof;
    }
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const bool hasWet = planet.ocean.surfaceWater > 0.0 && planet.ocean.oceanWet.size() == n;
    const bool hasMagma = planet.crust.magmaShare.size() == n;
    const bool hasFelsic = planet.crust.felsic.size() == n;
    const bool hasSed = planet.crust.sediment.size() == n;
    double totalArea = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double a = grid.area[i];
        totalArea += a;
        const double m = hasMagma ? std::clamp(double(planet.crust.magmaShare[i]), 0.0, 1.0)
                                  : (planet.state.magmaOceanClosed ? 0.0 : 1.0);
        const double absZ = std::clamp(std::abs(grid.centre[i].z), 0.0, 0.999999);
        const size_t bin = std::min(radiation::HeatContext::AlbedoBins - 1,
                                    size_t(absZ * double(radiation::HeatContext::AlbedoBins)));
        prof.magmaShare[bin] += a * m;
        const double solidArea = a * (1.0 - m);
        const bool isOcean = hasWet && planet.ocean.oceanWet[i] != 0;
        if (isOcean) {
            prof.oceanShare[bin] += solidArea;
        } else {
            const double fM = ((hasFelsic ? planet.crust.felsic[i] : 0.0) + (hasSed ? planet.crust.sediment[i] : 0.0)) / a;
            const double felsicCover = smooth01((fM - 1.0) / 10.0);
            prof.felsicShare[bin] += solidArea * felsicCover;
            prof.basaltShare[bin] += solidArea * (1.0 - felsicCover);
        }
    }
    if (totalArea > 0.0) {
        const double invA = 1.0 / totalArea;
        for (size_t b = 0; b < radiation::HeatContext::AlbedoBins; ++b) {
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
    return 0.039 * mantle::radiogenicHeatAt(age);
}

template<class Residual>
double solveTemperature(double lo, double hi, Residual residual) {
    if (hi - lo <= 1.0e-9) return std::midpoint(lo, hi);
    return core::illinoisRoot(lo, hi, residual(lo), residual(hi), residual, 60, 1.0e-12);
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
            if (near < far) return core::illinoisRoot(near, far, fNear, fFar, residual, 60, 1.0e-12);
            return core::illinoisRoot(far, near, fFar, fNear, residual, 60, 1.0e-12);
        }
        near = far;
        fNear = fFar;
    }
}

void setSurface(planet::Planet& planet, const SurfaceColumn& column, const rheology::LidConductance& lid,
                const radiation::HeatContext& ctx, const radiation::PlanetClouds& clouds,
                mantle::MantleWaterPartition mantleWater, carbon::MagmaCarbonPartition carbon, double kelvin,
                double incidentWm2, bool hasIceSheet, double mobileShare, double peakAnomaly) {
    const auto surface = surfacePartitionAt(column, mantleWater, carbon, kelvin);
    const auto& water = surface.water;
    // Linearize the flux balance at the solved boundary, including atmospheric horizontal
    // heat-transport conductance g_atm ∝ P^(2/3) (Showman et al. 2013; Koll & Abbot 2016) so thick
    // steam plateaus never spike surfaceThermalResponse to 1.0 (±200 K surface swings).
    const double mantleK = planet.state.mantlePotentialKelvin;
    const double conduction = interiorFlux(mantleK, kelvin - 1.0, lid, mobileShare)
                            - interiorFlux(mantleK, kelvin + 1.0, lid, mobileShare);
    const auto surfHi = surfacePartitionAt(column, mantleWater, carbon, kelvin + 1.0);
    const auto surfLo = surfacePartitionAt(column, mantleWater, carbon, kelvin - 1.0);
    const bool hasWaterHi = surfHi.water.vaporKgM2 > 0.0 || surfHi.water.liquidKgM2 > 0.0 || hasIceSheet;
    const bool hasWaterLo = surfLo.water.vaporKgM2 > 0.0 || surfLo.water.liquidKgM2 > 0.0 || hasIceSheet;
    const double rad =
        radiation::evaluatePlanetRadiation(ctx, clouds, surfHi.dry, surfHi.water.vaporKgM2, surfHi.water.liquidKgM2,
                                           kelvin + 1.0, incidentWm2, hasWaterHi).outgoingWm2
      - radiation::evaluatePlanetRadiation(ctx, clouds, surfLo.dry, surfLo.water.vaporKgM2, surfLo.water.liquidKgM2,
                                           kelvin - 1.0, incidentWm2, hasWaterLo).outgoingWm2;
    const auto gp = radiation::gasPressures(surface.dry, water.vaporKgM2);
    const double pTotalPa = std::max(0.0, gp.totalPa);
    // Horizontal atmospheric baroclinic eddy conductance (Stone 1972; Held 1999; Pierrehumbert 2010 §9.4;
    // Koll & Abbot 2016 Eqs. 7–11): heat-engine wind U = (eta * F * R_gas * T / (C_D * p_s))^(1/3)
    // and baroclinic eddy diffusivity K_eddy = c_e * U * min(R_p, L_D) with Rossby deformation radius
    // L_D = sqrt((R_gas / c_p) * R_gas * T) / (sqrt(2) * Omega), yielding:
    //   g_atm = c_e * (c_p / (g * R_p^2)) * min(R_p, L_D) * (eta * F * R_gas * T / C_D)^(1/3) * p_s^(2/3).
    double atmHorizontalConductance = 0.0;
    if (pTotalPa > 0.0) {
        constexpr double WaterMolarKg = 0.01801528;
        constexpr double SurfaceDragCd = 1.5e-3;        // Koll & Abbot (2016) Table 1
        constexpr double HeatEngineEfficiency = 0.01;   // Lorenz (1967); Koll & Abbot (2016) §2.2
        constexpr double BaroclinicEddyCoeff = 0.25;    // Stone (1972); Held (1999); Pierrehumbert (2010) §9.4
        constexpr double EarthOmegaRadS = 7.292115e-5;  // rad/s fallback if mantle.omega is unset
        const double totalMass = pTotalPa / physics::Gravity;
        const double vaporShare = totalMass > 0.0 ? std::clamp(water.vaporKgM2 / totalMass, 0.0, 1.0) : 0.0;
        const double cpAtm = std::lerp(DryHeatCapacity, VaporHeatCapacity, vaporShare);
        const double meanMolarKg = std::max(0.002, WaterMolarKg * gp.waterWeightToPartial);
        const double rGas = physics::MolarGasConstant / meanMolarKg;
        const double tAtm = std::max(100.0, kelvin);
        const double omega = planet.mantle.omega > 0.0 ? planet.mantle.omega : EarthOmegaRadS;
        const double fMidLat = std::numbers::sqrt2 * omega; // 2 * Omega * sin(45 deg)
        const double rossbyL = std::min(geometry::PlanetRadius, std::sqrt((rGas / cpAtm) * rGas * tAtm) / fMidLat);
        const double forcingWm2 = std::max(1.0, incidentWm2);
        const double windScale = core::approx::cbrt((HeatEngineEfficiency * forcingWm2 * rGas * tAtm) / SurfaceDragCd);
        atmHorizontalConductance = BaroclinicEddyCoeff * (cpAtm / (physics::Gravity * geometry::PlanetRadius * geometry::PlanetRadius))
            * rossbyL * windScale * core::approx::cbrt(pTotalPa * pTotalPa);
    }
    planet.state.surfaceThermalResponse = conduction > 0.0
        ? conduction / (conduction + std::max(0.0, rad) + 2.0 * atmHorizontalConductance)
        : 0.0;
    planet.climate.surfaceKelvin = kelvin;
    planet.state.equilibratingMeltKgM2 = mantleWater.meltKgM2;
    planet.ledger.dissolvedWater = (water.dissolvedKgM2 + mantleWater.isolatedKgM2) / WaterToColumnMass;
    planet.ledger.trappedWater = mantleWater.trappedKgM2 / WaterToColumnMass;
    planet.ocean.surfaceWater = water.liquidKgM2 / WaterToColumnMass;
    if (carbon.mobileKgM2 > 0.0)
        carbon::commitMagmaCarbon(planet, surface.dry.carbonWeightPa / physics::Gravity, surface.mantleCarbonKgM2);

    // Reversible magma-ocean rheological lock-up unified at phi_c = 0.35 (Monteux et al. 2016):
    // closes once shallow melt drops below 0.35 and peak surface cools below the 0.35 melt boundary,
    // and reopens during Red Giant remelting (melt > 0.40 or surface >= liquidus).
    const double shallowMelt = mantle::shallowMeltFraction(mantleK);
    constexpr double StiffBoundaryK = mantle::PrimordialSolidusK + 0.35 * (mantle::PrimordialLiquidusK - mantle::PrimordialSolidusK);
    if (!planet.state.magmaOceanClosed) {
        planet.state.magmaOceanClosed = shallowMelt <= 0.35
            && kelvin + planet.state.surfaceThermalResponse * peakAnomaly <= StiffBoundaryK;
    } else if (shallowMelt > 0.40 || kelvin >= mantle::PrimordialLiquidusK) {
        planet.state.magmaOceanClosed = false;
    }
    if (planet.state.magmaOceanClosed) planet.carbon.equilibratingMol = 0.0;
}

} // namespace

double surfaceEnthalpyJm2(const planet::Planet& planet) {
    const auto column = surfaceColumn(planet);
    const double dissolvedAndTrapped = (planet.ledger.dissolvedWater + planet.ledger.trappedWater) * WaterToColumnMass;
    return atmosphereEnthalpy(column, column.dry, vaporWaterVolume(planet) * WaterToColumnMass,
                              planet.ocean.surfaceWater * WaterToColumnMass, dissolvedAndTrapped,
                              planet.climate.surfaceKelvin);
}

double planetTropopauseKelvin(const planet::Planet& planet) {
    return radiation::radiativeSkinKelvin(absorbedShortwave(planet.time, planet.state.bondAlbedo));
}

void updateSurfaceBoilingPoint(planet::Planet& planet) {
    planet.state.surfacePressurePa = radiation::gasPressures(dryGases(planet), vaporWaterVolume(planet) * WaterToColumnMass).totalPa;
    planet.state.boilingKelvin = radiation::boilingPointK(planet.state.surfacePressurePa);
}

double mobileLidShareFor(const planet::Planet& planet) {
    if (!planet.state.magmaOceanClosed || !planet.grid || !planet.tectonics.nucleated) return 1.0;
    // Area-weighted RMS lid speed governs the global mobile-to-stagnant lid transition
    // (rather than a single outlier cell peak velocity).
    const double speed = planet.lid.rmsLidSpeedMPerYear > 0.0
        ? planet.lid.rmsLidSpeedMPerYear
        : planet.lid.peakLidSpeedMPerYear;
    return smooth01((speed - 0.001) / 0.009);
}

radiation::HeatContext planetHeatContext(const planet::Planet& planet) {
    return buildHeatContext(planet);
}

void initializePlanetHeat(planet::Planet& planet) {
    const SurfaceColumn column = surfaceColumn(planet);
    const rheology::LidConductance lid = rheology::lidConductance(planet.grid.get(), planet.lid.solidLid, planet.state.lithosphereM);
    const radiation::HeatContext ctx = buildHeatContext(planet);
    // Gate surface snow, sea-ice, and cloud albedo strictly on actual surface + atmospheric
    // water (vapor + liquid + continental ice sheets), never mantle or crustal bound water.
    const bool hasIceSheet = planet.ledger.iceSheetWater > 0.0;
    const auto hasSurfaceWater = [hasIceSheet](const radiation::WaterPartition& w) {
        return w.vaporKgM2 > 0.0 || w.liquidKgM2 > 0.0 || hasIceSheet;
    };
    const double potentialK = planet.state.mantlePotentialKelvin;
    const double mobileShare = ctx.mobileLidShare;
    const double incidentWm2 = incidentShortwaveWm2(0.0);
    planet.state.equilibratingMeltKgM2 = mantle::mantleMeltMassKgM2(potentialK);
    const auto mantleWater = mantle::mantleWaterAt(planetMantleWaterInput(planet), potentialK);
    const auto carbon = carbon::magmaCarbonAt(planet, mantleWater.meltKgM2);

    radiation::PlanetClouds clouds;
    const auto evalInit = [&](double candidate) {
        const auto surface = surfacePartitionAt(column, mantleWater, carbon, candidate);
        const auto rad = radiation::evaluatePlanetRadiation(ctx, clouds, surface.dry,
                                                            surface.water.vaporKgM2, surface.water.liquidKgM2,
                                                            candidate, incidentWm2, hasSurfaceWater(surface.water));
        const double res = interiorFlux(potentialK, candidate, lid, mobileShare) + rad.absorbedWm2 - rad.outgoingWm2;
        return std::tuple{rad, res, surface};
    };
    double kelvin = solveSurfaceKelvin(potentialK, potentialK + 400.0, [&](double candidate) {
        return std::get<1>(evalInit(candidate));
    });
    const auto [clearRad, unusedClearRes, surf0] = evalInit(kelvin);
    (void)clearRad; (void)unusedClearRes;
    clouds = radiation::preparePlanetClouds(ctx, surf0.dry, surf0.water.vaporKgM2, kelvin, incidentWm2,
                                            std::max(0.0, interiorFlux(potentialK, kelvin, lid, mobileShare)),
                                            hasSurfaceWater(surf0.water));
    if (clouds.stock.massKgM2() > 0.0) {
        kelvin = solveSurfaceKelvin(kelvin, potentialK + 400.0, [&](double candidate) {
            return std::get<1>(evalInit(candidate));
        });
    }
    const auto [finalRad, unusedRes, unusedSurf] = evalInit(kelvin);
    (void)unusedRes; (void)unusedSurf;
    planet.state.bondAlbedo = finalRad.bondAlbedo;
    setSurface(planet, column, lid, ctx, clouds, mantleWater, carbon, kelvin, incidentWm2, hasIceSheet,
               mobileShare, ctx.peakMantleAnomaly);
    planet.state.mantleHeatFlux = interiorFlux(potentialK, kelvin, lid, mobileShare);
    planet.state.innerCoreRadiusM = mantle::innerCoreRadiusM(planet.state.coreKelvin);
    planet.state.cmbHeatFlux = mantle::cmbHeatFluxSurfaceWm2(planet.state.coreKelvin, potentialK);
    planet.state.magneticFieldMicroT = geodynamoFieldMicroT(planet.state.coreKelvin, planet.state.cmbHeatFlux,
                                                            planet.state.innerCoreRadiusM, 0.0);
    updateSurfaceBoilingPoint(planet);
}

PlanetHeatFlux stepPlanetHeat(planet::Planet& planet, double midAge, double seconds,
                              const rheology::LidConductance& lid, const radiation::HeatContext* context,
                              const radiation::PlanetClouds* initialClouds,
                              radiation::PlanetClouds* initialCloudsOut) {
    const SurfaceColumn column = surfaceColumn(planet);
    const radiation::HeatContext localCtx = context ? *context : buildHeatContext(planet);
    // Gate surface snow, sea-ice, and cloud albedo strictly on actual surface + atmospheric
    // water (vapor + liquid + continental ice sheets), never mantle or crustal bound water.
    const bool hasIceSheet = planet.ledger.iceSheetWater > 0.0;
    const auto hasSurfaceWater = [hasIceSheet](const radiation::WaterPartition& w) {
        return w.vaporKgM2 > 0.0 || w.liquidKgM2 > 0.0 || hasIceSheet;
    };
    const double oldPotential = planet.state.mantlePotentialKelvin;
    const double oldSurfaceE = surfaceEnthalpyJm2(planet);
    const double oldMantleE = mantle::mantleEnthalpyJm2(oldPotential);
    const double mobileShare = localCtx.mobileLidShare;
    const double incidentWm2 = incidentShortwaveWm2(midAge);

    // Prepare deep convective and marine stratocumulus cloud decks outside the
    // surface-temperature root solve, using the equilibrium vapor at surfaceKelvin.
    const auto cloudsAt = [&](double refKelvin, double refPotential, double refInteriorWm2) {
        const auto mW = mantle::mantleWaterAt(planetMantleWaterInput(planet), refPotential);
        const auto mC = carbon::magmaCarbonAt(planet, mW.meltKgM2);
        const auto sP = surfacePartitionAt(column, mW, mC, refKelvin);
        return radiation::preparePlanetClouds(localCtx, sP.dry, sP.water.vaporKgM2, refKelvin, incidentWm2,
                                              std::max(0.0, refInteriorWm2), hasSurfaceWater(sP.water));
    };
    radiation::PlanetClouds clouds = initialClouds
        ? *initialClouds
        : cloudsAt(planet.climate.surfaceKelvin, oldPotential, planet.state.mantleHeatFlux);
    if (initialCloudsOut && !initialClouds) *initialCloudsOut = clouds;

    // Separate crustal U/Th/K radiogenics (~7-8 TW on mature Earth) from depleted mantle
    // radiogenics (~12-13 TW) and couple an explicit finite core thermal reservoir (Barnes et al. 2020; Nimmo 2015).
    const double bseRad = bseRadiogenicFlux(midAge);
    const double crustalShare = localCtx.crustalRadShare;
    const double crustalRad = bseRad * crustalShare;
    const double mantleRad = bseRad - crustalRad;

    if (!(seconds > 0.0) || !std::isfinite(seconds)) {
        const double oldCoreK = planet.state.coreKelvin > 0.0 ? planet.state.coreKelvin : 5250.0;
        const double cmbFlux0 = mantle::cmbHeatFluxSurfaceWm2(oldCoreK, oldPotential);
        const auto mW = mantle::mantleWaterAt(planetMantleWaterInput(planet), oldPotential);
        const auto mC = carbon::magmaCarbonAt(planet, mW.meltKgM2);
        const auto sP = surfacePartitionAt(column, mW, mC, planet.climate.surfaceKelvin);
        const auto rad = radiation::evaluatePlanetRadiation(localCtx, clouds, sP.dry, sP.water.vaporKgM2,
                                                            sP.water.liquidKgM2, planet.climate.surfaceKelvin, incidentWm2,
                                                            hasSurfaceWater(sP.water));
        const double qInt = interiorFlux(oldPotential, planet.climate.surfaceKelvin, lid, mobileShare);
        const double cond = qInt > 0.0 ? std::max(0.0, qInt - 0.5 * crustalRad) : qInt;
        return {rad.absorbedWm2, rad.outgoingWm2, cond + crustalRad + planet.state.heatPipeFlux,
                bseRad + cmbFlux0, cond, mantle::mantleBoundaryDepth(oldPotential, planet.climate.surfaceKelvin, mobileShare)};
    }

    // Advance finite core thermal reservoir via simultaneous implicit core-mantle exchange.
    const double oldCoreK = planet.state.coreKelvin > 0.0 ? planet.state.coreKelvin : 5250.0;
    const double oldIcR = mantle::innerCoreRadiusM(oldCoreK);
    const mantle::CoreHeatExchange coreEx = mantle::exchangeCoreHeat(oldCoreK, oldPotential, seconds);
    const double newCoreK = coreEx.boundaryKelvin;
    const double cmbFlux = seconds > 0.0
        ? coreEx.toMantleJm2 / seconds
        : mantle::cmbHeatFluxSurfaceWm2(oldCoreK, oldPotential);
    const double newIcR = mantle::innerCoreRadiusM(newCoreK);
    const double dIcMassKgS = seconds > 0.0
        ? mantle::CoreMassKg * std::max(0.0, (newIcR * newIcR * newIcR - oldIcR * oldIcR * oldIcR)
                                     / (mantle::CoreRadiusM * mantle::CoreRadiusM * mantle::CoreRadiusM)) / seconds
        : 0.0;

    const double totalInteriorSource = bseRad + cmbFlux;
    const double drivingEnergy = oldMantleE + seconds * (mantleRad + cmbFlux - planet.state.magmaExtractionFlux);
    const double drivingTemperature = mantle::mantlePotentialFromEnthalpy(drivingEnergy);
    const double advected = planet.state.heatPipeFlux;

    struct Exchange {
        double potential;
        double conductive;
        double absorbed;
        double albedo;
        double skinKelvin;
        double outgoing;
        mantle::MantleWaterPartition mantle;
        carbon::MagmaCarbonPartition carbon;
        double residual;
    };
    // Continental crustal radiogenic heat generated inside the upper conductive lithosphere
    // blankets the underlying mantle (1D steady conduction reduces mantle conductive loss by
    // ~0.5 * crustalRad while total surface heat flow remains q_mantle + crustalRad; Jaupart et al. 2015).
    const double crustalBlanket = 0.5 * crustalRad;
    // Evaluate residual with a given cloud deck, or linearly blended between two
    // endpoint cloud decks over a narrow bracket [lo, hi] so illinoisRoot sees a
    // C0-continuous residual without calling preparePlanetClouds inside inner iterations.
    const auto stateWithBlend = [&](double kelvin, const radiation::PlanetClouds& cLo,
                                    const radiation::PlanetClouds& cHi, double blendW) {
        const auto mantleRes = [&](double t) {
            const double qInt = interiorFlux(t, kelvin, lid, mobileShare);
            const double mantleLoss = qInt > 0.0 ? std::max(0.0, qInt - crustalBlanket) : qInt;
            return drivingEnergy - mantle::mantleEnthalpyJm2(t) - seconds * mantleLoss;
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
                    : core::illinoisRoot(tLo, tHi, ftLo, ftHi, mantleRes, 60, 1.0e-12);
            } else {
                potential = solveTemperature(pLo, pHi, mantleRes);
            }
        }
        const double conductive = (drivingEnergy - mantle::mantleEnthalpyJm2(potential)) / seconds;
        const auto mantleWater = mantle::mantleWaterAt(planetMantleWaterInput(planet), potential);
        const auto carbon = carbon::magmaCarbonAt(planet, mantleWater.meltKgM2);
        const auto surface = surfacePartitionAt(column, mantleWater, carbon, kelvin);
        const auto rad = radiation::evaluatePlanetRadiationBlended(localCtx, cLo, cHi, blendW, surface.dry,
                                                                   surface.water.vaporKgM2, surface.water.liquidKgM2,
                                                                   kelvin, incidentWm2, hasSurfaceWater(surface.water));
        const double dissolvedAndTrapped = surface.water.dissolvedKgM2 + mantleWater.isolatedKgM2 + mantleWater.trappedKgM2;
        const double energy = atmosphereEnthalpy(column, surface.dry, surface.water.vaporKgM2,
                                                 surface.water.liquidKgM2, dissolvedAndTrapped, kelvin);
        return Exchange{potential, conductive, rad.absorbedWm2, rad.bondAlbedo, rad.skinKelvin, rad.outgoingWm2,
                        mantleWater, carbon,
                        conductive + crustalRad + advected + rad.absorbedWm2 - rad.outgoingWm2
                            - (energy - oldSurfaceE) / seconds};
    };

    const double maxSkinK = radiation::radiativeSkinKelvin(absorbedShortwave(midAge, 0.04));
    const double maxBracketK = std::max({planet.climate.surfaceKelvin, oldPotential, maxSkinK * 2.0}) + 600.0;
    constexpr double MinKelvin = 100.0;

    // Bracket the root using temperature-consistent clouds at each stepping node
    // (preventing stale clouds from overshooting across climate bifurcations), then
    // converge inside the narrow bracket with smoothly blended endpoint cloud decks.
    double near = std::clamp(planet.climate.surfaceKelvin, MinKelvin, maxBracketK);
    radiation::PlanetClouds cloudsNear = clouds;
    auto exNear = stateWithBlend(near, cloudsNear, cloudsNear, 0.0);
    double kelvin = near;
    auto exchange = exNear;
    if (std::isfinite(exNear.residual) && exNear.residual != 0.0) {
        const double direction = exNear.residual > 0.0 ? 1.0 : -1.0;
        double subStepK = 5.0;
        for (;;) {
            const double spacing = near < 700.0 ? subStepK : 0.05 * near;
            const double far = std::clamp(near + direction * spacing, MinKelvin, maxBracketK);
            if (far == near) {
                kelvin = near;
                clouds = cloudsNear;
                exchange = exNear;
                break;
            }
            radiation::PlanetClouds cloudsFar = cloudsAt(far, exNear.potential, exNear.conductive + crustalRad + advected);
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
                const radiation::PlanetClouds& cLo = near < far ? cloudsNear : cloudsFar;
                const radiation::PlanetClouds& cHi = near < far ? cloudsFar : cloudsNear;
                const double fLo = near < far ? exNear.residual : exFar.residual;
                const double fHi = near < far ? exFar.residual : exNear.residual;
                const double span = hi - lo;
                kelvin = core::illinoisRoot(lo, hi, fLo, fHi, [&](double candidate) {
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
            subStepK = std::min(20.0, subStepK * 1.6);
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
               incidentWm2, hasIceSheet, mobileShare, localCtx.peakMantleAnomaly);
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
            const auto pressures = radiation::gasPressures(dryGases(planet), vaporKgM2);
            const double totalPa = std::max(1.0, pressures.totalPa);
            const double surfMixing = pressures.vaporPa / totalPa;
            // Cold-trap mixing ratio at the radiative tropopause (Murphy & Koop 2005 ice saturation
            // below 273 K), opening smoothly into the moist/runaway greenhouse when H₂O becomes a
            // major atmospheric constituent (Kasting 1988; Wordsworth & Pierrehumbert 2013:
            // high background CO₂/N₂ pressure protects the cold trap until surfMixing > 0.10).
            const double tropSatPa = radiation::saturatedWaterPressurePa(std::max(180.0, skinKelvin));
            const double coldTrapMixing = std::min(surfMixing, tropSatPa / totalPa);
            const double moistOpen = smooth01((surfMixing - 0.10) / 0.35);
            const double tropMixing = std::min(surfMixing, std::max(coldTrapMixing, surfMixing * moistOpen));

            // Hunten (1973) diffusion-limited H₂O-equivalent escape (~3.0e-9 * f_H2O kg/(m² s)).
            const double diffLimitKgM2s = 3.0e-9 * tropMixing;
            // Ribas et al. (2005) solar XUV decay (t_sun/4.57 Gyr)^(-1.23) + post-main-sequence
            // EUV/FUV photolysis growth (Ramirez & Kaltenegger 2016) with Watson et al. (1981)
            // energy-limited escape (~2.2e-11 kg/(m² s) at 1x modern XUV).
            const astronomy::DeepTime sky = astronomy::deepTimeAt(midAge);
            const double xuvAgeRatio = std::max(0.08e9, sky.sunAge) / astronomy::SunAgeToday;
            const double orbitRatio = astronomy::EarthOrbitAxis / std::max(astronomy::EarthOrbitAxis, sky.earthOrbitAxis);
            const double lumRatio = sky.luminosity / astronomy::SolarLuminosity;
            const double xuvScale = core::exact::pow(xuvAgeRatio, -1.23) * (orbitRatio * orbitRatio);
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
                const double currentO2KgM2 = planet.state.oxygenBar * Bar / physics::Gravity;
                planet.state.oxygenBar = std::max(0.0, currentO2KgM2 + netO2KgM2) * physics::Gravity / Bar;
                const double energyAfter = surfaceEnthalpyJm2(planet);
                outgoingFlux += (energyBefore - energyAfter) / seconds;
            }
        }
        // Exposed molten magma ocean (e.g. Red Giant surface remelting) scrubs pre-existing
        // abiotic O₂ via FeO oxidation even after atmospheric water is exhausted (Schaefer et al. 2016).
        if (!planet.state.magmaOceanClosed && planet.state.oxygenBar > 0.0) {
            const double energyBefore = surfaceEnthalpyJm2(planet);
            const double scrubFrac = -core::exact::expm1(-seconds / (1.0e5 * astronomy::JulianYear));
            planet.state.oxygenBar = std::max(0.0, planet.state.oxygenBar * (1.0 - scrubFrac));
            const double energyAfter = surfaceEnthalpyJm2(planet);
            outgoingFlux += (energyBefore - energyAfter) / seconds;
        }
        // Volcanic basalt FeO (~8 wt% FeO -> ~0.009 kg O₂/kg rock) scrubs residual abiotic O₂
        // even after atmospheric water is exhausted.
        if (planet.state.oxygenBar > 0.0 && planet.state.volcanicExtrusionKgM2s > 0.0) {
            const double energyBefore = surfaceEnthalpyJm2(planet);
            const double volcFeOSinkKgM2 = 0.009 * planet.state.volcanicExtrusionKgM2s * seconds;
            const double currentO2KgM2 = planet.state.oxygenBar * Bar / physics::Gravity;
            planet.state.oxygenBar = std::max(0.0, currentO2KgM2 - volcFeOSinkKgM2) * physics::Gravity / Bar;
            const double energyAfter = surfaceEnthalpyJm2(planet);
            outgoingFlux += (energyBefore - energyAfter) / seconds;
        }
    }
    updateSurfaceBoilingPoint(planet);
    return {absorbed, outgoingFlux, planet.state.mantleHeatFlux, totalInteriorSource, exchange.conductive,
            mantle::mantleBoundaryDepth(exchange.potential, kelvin, mobileShare)};
}

} // namespace derivean::sim
