#include "planet/fn/PlanetHeatInternal.hpp"

#include "astronomy/constant/DeepTime.hpp"
#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Exact.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/CoreHeat.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "radiation/fn/PlanetRadiation.hpp"
#include "rheology/fn/LidConductance.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::planet {

double interiorFlux(double potentialKelvin, double surfaceKelvin, const rheology::LidConductance& lid, double mobileShare) {
    const double boundary = mantle::mantleBoundaryDepth(potentialKelvin, surfaceKelvin, mobileShare);
    // Conductive lid and convective TBL use the thicker controlling layer within each column,
    // combined in parallel across the sphere. See the thermal resistance entry in credits/planet.md.
    return mantle::SilicateConductivity * (potentialKelvin - surfaceKelvin) * lid.inverseMetres(boundary);
}

// Surface geodynamo dipole intensity (uT) from convective buoyancy power
// (Christensen & Aubert 2006; Nimmo 2015, Treatise on Geophysics Vol. 8, Ch. 8.02,
// Table 3 & Eqs. 32, 50-60). Combines superadiabatic thermal Carnot work, inner-core
// latent Carnot work, and compositional gravitational energy release (Carnot efficiency 1).
double geodynamoFieldMicroT(double coreCmbK, double qCmbSurfaceWm2, double innerCoreRadiusM, double dInnerCoreMassKgS) {
    if (innerCoreRadiusM >= 0.98 * mantle::CoreRadiusM || qCmbSurfaceWm2 <= 0.0) return 0.0;
    constexpr double CoreAdiabatScaleM = 6.34e6;        // Nimmo (2015) / Barnes et al. (2020) Table 10
    constexpr double CoreLatentHeatJkg = 750.0e3;       // J/kg, Nimmo (2015) Table 3
    constexpr double CompositionalDensityJump = 600.0;  // kg/m^3, ICB light-element jump, Nimmo (2015) Table 3
    constexpr double GravitationalConstant = 6.67430e-11; // m^3/(kg s^2), CODATA 2018
    const double rc = mantle::CoreRadiusM;
    const double ric = std::clamp(innerCoreRadiusM, 0.0, rc);
    const double rc2 = rc * rc, ric2 = ric * ric;
    const double rc3 = rc2 * rc, ric3 = ric2 * ric;
    const double rc5 = rc3 * rc2, ric5 = ric3 * ric2;
    const double meanR2 = rc3 > ric3 ? 0.6 * (rc5 - ric5) / (rc3 - ric3) : rc2;
    const double invAdiabat2 = 1.0 / (CoreAdiabatScaleM * CoreAdiabatScaleM);
    const double qCmbWatts = qCmbSurfaceWm2 * HeatPlanetArea;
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
    // Present Earth reference (~1.0 TW core buoyancy/dissipation power -> ~35 uT surface dipole;
    // Christensen & Aubert 2006; Nimmo 2015 Table 3).
    const double shellFactor = std::clamp(1.0 - ric / rc, 0.0, 1.0);
    return 35.0 * core::exact::cbrt(totalPower / 1.0e12) * std::sqrt(shellFactor);
}

double incidentShortwaveWm2(double age) {
    const astronomy::DeepTime sky = astronomy::deepTimeAt(age);
    const double orbit = sky.earthOrbitAxis > 0.0 ? sky.earthOrbitAxis : astronomy::EarthOrbitAxis;
    return sky.luminosity / (16.0 * std::numbers::pi * orbit * orbit);
}

double absorbedShortwave(double age, double albedo) {
    return (1.0 - std::clamp(albedo, 0.0, 0.99)) * incidentShortwaveWm2(age);
}

double bseRadiogenicFlux(double age) {
    // Bulk Silicate Earth 4-isotope radiogenic production (~20 TW = 0.039 W/m^2 at present;
    // Turcotte & Schubert 2014, Table 4.2; Jaupart et al. 2015).
    return 0.039 * mantle::radiogenicHeatAt(age);
}

double planetTropopauseKelvin(const Planet& planet) {
    return radiation::radiativeSkinKelvin(absorbedShortwave(planet.time, planet.state.bondAlbedo));
}

void updateSurfaceBoilingPoint(Planet& planet) {
    planet.state.surfacePressurePa = radiation::gasPressures(dryGases(planet), vaporWaterVolume(planet) * WaterToColumnMass).totalPa;
    planet.state.boilingKelvin = radiation::boilingPointK(planet.state.surfacePressurePa);
}

double mobileLidShareFor(const Planet& planet) {
    if (!planet.state.magmaOceanClosed || !planet.grid || !planet.tectonics.nucleated) return 1.0;
    // Area-weighted RMS lid speed governs the global mobile-to-stagnant lid transition
    // (rather than a single outlier cell peak velocity).
    const double speed = planet.lid.rmsLidSpeedMPerYear > 0.0
        ? planet.lid.rmsLidSpeedMPerYear
        : planet.lid.peakLidSpeedMPerYear;
    return heatSmooth01((speed - 0.001) / 0.009);
}

// Precompute latitude-binned ocean/basalt/felsic/magma surface fractions and spatial thermal context
// from committed geometry (strictly seek-deterministic: never reads derived climate fields).
radiation::HeatContext planetHeatContext(const Planet& planet) {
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
            const double felsicCover = heatSmooth01((fM - 1.0) / 10.0);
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

} // namespace derivean::planet
