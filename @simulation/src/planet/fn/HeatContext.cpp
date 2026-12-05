#include "planet/fn/PlanetHeatInternal.hpp"

#include "astronomy/constant/DeepTime.hpp"
#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "mantle/fn/CoreHeat.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Silicate.hpp"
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
    return petrology::SilicateConductivity * (potentialKelvin - surfaceKelvin) * lid.inverseMetres(boundary);
}

// Surface geodynamo dipole intensity (uT) and deterministic deep-time polarity reversals from
// convective buoyancy power above the core adiabatic threshold (Christensen & Aubert 2006;
// Driscoll & Bercovici 2014; Nimmo 2015, Treatise on Geophysics Vol. 8, Ch. 8.02).
GeodynamoState evaluateGeodynamo(uint64_t seed, double timeYears, double coreCmbK,
                                 double qCmbSurfaceWm2, double innerCoreRadiusM, double dInnerCoreMassKgS) {
    GeodynamoState out{};
    const double qAdiabatWatts = 10.0e12 * (std::max(0.0, coreCmbK) / 4000.0); // Pozzo et al. 2012; Driscoll & Bercovici 2014
    out.adiabaticHeatWatts = qAdiabatWatts;
    const double qCmbWatts = std::max(0.0, qCmbSurfaceWm2) * HeatPlanetArea;
    out.supercriticality = qAdiabatWatts > 0.0 ? (qCmbWatts / qAdiabatWatts) : 0.0;
    if (innerCoreRadiusM >= 0.98 * mantle::CoreRadiusM || qCmbSurfaceWm2 <= 0.0) return out;

    constexpr double CoreAdiabatScaleM = 6.34e6;
    constexpr double CoreLatentHeatJkg = 750.0e3;
    constexpr double CompositionalDensityJump = 600.0;
    constexpr double GravitationalConstant = 6.67430e-11;
    const double rc = mantle::CoreRadiusM;
    const double ric = std::clamp(innerCoreRadiusM, 0.0, rc);
    const double rc2 = rc * rc, ric2 = ric * ric;
    const double rc3 = rc2 * rc, ric3 = ric2 * ric;
    const double rc5 = rc3 * rc2, ric5 = ric3 * ric2;
    const double meanR2 = rc3 > ric3 ? 0.6 * (rc5 - ric5) / (rc3 - ric3) : rc2;
    const double invAdiabat2 = 1.0 / (CoreAdiabatScaleM * CoreAdiabatScaleM);

    // Superadiabatic thermal Carnot work (negative subadiabatic sink offsets compositional buoyancy;
    // Driscoll & Bercovici 2014 Eq. 20; Nimmo 2015 Eqs. 51-58).
    const double thermalCarnot = -core::exact::expm1(-std::max(0.0, rc2 - meanR2) * invAdiabat2);
    const double netThermalPower = thermalCarnot * (qCmbWatts - qAdiabatWatts);
    const double latentCarnot = -core::exact::expm1(-std::max(0.0, rc2 - ric2) * invAdiabat2);
    const double gravEnergyPerKg = (2.0 * std::numbers::pi / 3.0) * GravitationalConstant
        * CompositionalDensityJump * std::max(0.0, meanR2 - ric2);
    const double icPower = std::max(0.0, dInnerCoreMassKgS) * (gravEnergyPerKg + latentCarnot * CoreLatentHeatJkg);
    const double totalPower = std::max(0.0, netThermalPower + icPower);
    out.dynamoPowerWatts = totalPower;
    if (!(totalPower > 0.0)) return out;

    // Christensen & Aubert (2006) buoyancy-power scaling (~1 TW -> ~35 uT surface dipole).
    const double shellFactor = std::clamp(1.0 - ric / rc, 0.0, 1.0);
    const double baseDipole = 35.0 * core::exact::cbrt(totalPower / 1.0e12) * std::sqrt(shellFactor);
    out.unreversedDipoleMicroT = baseDipole;

    // O(1) deterministic polarity chrons & smooth low-dipole reversal/excursion windows driven by
    // (seed, timeYears, supercriticality); strictly step-history and worker-count invariant.
    constexpr double ChronSlotYr = 2.5e5;
    const uint64_t magSeed = core::stream(seed, 0x47454F44ULL); // "GEOD"
    const double revProp = std::clamp(0.18 + 0.38 * std::clamp(out.supercriticality - 0.85, 0.0, 1.8), 0.18, 0.86);
    const auto knotTime = [&](int64_t k) {
        const double u = core::unit(core::hash(magSeed, uint64_t(k) * 3ULL + 1ULL));
        return (double(k) + 0.18 + 0.64 * u) * ChronSlotYr;
    };
    const auto slotPolarity = [&](int64_t k) {
        const int64_t macro = k >= 0 ? (k / 8) : -((-k + 7) / 8);
        const int macroSign = (core::hash(magSeed, uint64_t(macro) + 0xA5A5A5ULL) & 1ULL) ? 1 : -1;
        const double uFlip = core::unit(core::hash(magSeed, uint64_t(k) * 3ULL + 2ULL));
        if (uFlip < revProp) return (core::hash(magSeed, uint64_t(k) * 3ULL + 3ULL) & 1ULL) ? 1 : -1;
        return macroSign;
    };
    const double t = std::isfinite(timeYears) ? timeYears : 0.0;
    int64_t k = int64_t(std::floor(t / ChronSlotYr));
    while (knotTime(k) > t) --k;
    while (knotTime(k + 1) <= t) ++k;
    out.magneticPolarity = slotPolarity(k);

    const double halfWin = 22'000.0 * (0.85 + 0.35 * revProp);
    double rev = 0.0;
    for (int64_t b : {k, k + 1}) {
        const double dt = std::abs(t - knotTime(b));
        if (slotPolarity(b - 1) != slotPolarity(b)) {
            if (dt < halfWin) rev = std::max(rev, 0.5 * (1.0 + core::exact::cos(std::numbers::pi * dt / halfWin)));
        } else if (dt < 0.65 * halfWin) {
            const double uExc = core::unit(core::hash(magSeed, uint64_t(b) * 3ULL + 4ULL));
            if (uExc < 0.35 * revProp) {
                const double amp = 0.40 + 0.30 * core::unit(core::hash(magSeed, uint64_t(b) * 3ULL + 5ULL));
                rev = std::max(rev, amp * 0.5 * (1.0 + core::exact::cos(std::numbers::pi * dt / (0.65 * halfWin))));
            }
        }
    }
    out.reversalFactor = std::clamp(rev, 0.0, 1.0);
    out.dipoleFieldMicroT = baseDipole * (1.0 - 0.82 * out.reversalFactor);
    return out;
}

double geodynamoFieldMicroT(double coreCmbK, double qCmbSurfaceWm2, double innerCoreRadiusM, double dInnerCoreMassKgS) {
    return evaluateGeodynamo(0, 0.0, coreCmbK, qCmbSurfaceWm2, innerCoreRadiusM, dInnerCoreMassKgS).unreversedDipoleMicroT;
}

double magnetopauseStandoffRp(double magneticFieldMicroT, double solarWindPressureRatio) {
    const double b = std::max(0.0, magneticFieldMicroT);
    if (!(b > 0.0)) return 1.0;
    const double pSw = std::max(1.0e-3, solarWindPressureRatio);
    // Chapman-Ferraro balance: R_mp / R_p = 10 * (B / 30 uT)^(1/3) * (P_sw / P_sw0)^(-1/6) (Gunell et al. 2018).
    return std::max(1.0, 10.0 * core::exact::cbrt(b / 30.0) * core::exact::pow(pSw, -1.0 / 6.0));
}

void updateSnowballState(Planet& planet, double freezeK) {
    const bool hasWater = planet.ocean.surfaceWater > 0.0 || planet.ledger.iceSheetWater > 0.0;
    if (!planet.state.magmaOceanClosed || !hasWater) {
        planet.state.snowballActive = false;
        return;
    }
    const double tSurf = planet.climate.surfaceKelvin;
    // Ice-albedo Snowball hysteresis (Hoffman et al. 1998; Pierrehumbert 2004): latch when equatorial sea ice
    // closes and Bond albedo rises >= 0.45; exit once greenhouse warming breaches the melt threshold.
    if (!planet.state.snowballActive) {
        if (tSurf <= freezeK - 21.0 && planet.state.bondAlbedo >= 0.45) {
            planet.state.snowballActive = true;
            planet.state.capCarbonatePulseM = 0.0;
        }
    } else if (tSurf >= freezeK - 5.0) {
        planet.state.snowballActive = false;
    }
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
    const auto boiling = radiation::surfaceBoilingPoint(dryGases(planet), vaporWaterVolume(planet) * WaterToColumnMass);
    planet.state.surfacePressurePa = boiling.surfacePressurePa;
    planet.state.boilingKelvin = boiling.boilingKelvin;
}

double mobileLidShareFor(const Planet& planet) {
    return rheology::mobileLidShare(planet.state.magmaOceanClosed && planet.grid && planet.tectonics.nucleated,
                                    planet.lid.rmsLidSpeedMPerYear, planet.lid.peakLidSpeedMPerYear);
}

// Precompute latitude-binned ocean/basalt/felsic/magma surface fractions and spatial thermal context
// from committed geometry (strictly seek-deterministic: never reads derived climate fields).
radiation::HeatContext planetHeatContext(const Planet& planet) {
    radiation::HeatContext prof;
    prof.benchmark = planet.radiativeBenchmark;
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
