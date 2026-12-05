#include "planet/fn/PlanetHeatInternal.hpp"
#include "planet/fn/StepPlanetHeat.hpp"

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
namespace {

constexpr double ChronSlotYr = 2.5e5;

uint64_t geodynamoSeed(uint64_t seed) { return core::stream(seed, 0x47454F44ULL); } // "GEOD"

double geodynamoKnotTime(uint64_t magSeed, int64_t k) {
    return (double(k) + 0.18 + 0.64 * core::unit(core::hash(magSeed, uint64_t(k) * 3ULL + 1ULL))) * ChronSlotYr;
}

// Chron polarity depends strictly on (seed, chronIndex), never on instantaneous CMB flux,
// so supercriticality variations cannot flip a full-strength dipole mid-chron.
int geodynamoSlotPolarity(uint64_t magSeed, int64_t k) {
    const int64_t macro = k >= 0 ? (k / 8) : -((-k + 7) / 8);
    const int macroSign = (core::hash(magSeed, uint64_t(macro) + 0xA5A5A5ULL) & 1ULL) ? 1 : -1;
    const double uFlip = core::unit(core::hash(magSeed, uint64_t(k) * 3ULL + 2ULL));
    return uFlip < 0.40 ? ((core::hash(magSeed, uint64_t(k) * 3ULL + 3ULL) & 1ULL) ? 1 : -1) : macroSign;
}

double geodynamoRevProp(double supercriticality) {
    return std::clamp(0.18 + 0.38 * std::clamp(supercriticality - 0.85, 0.0, 1.8), 0.18, 0.86);
}

struct KnotWindow { double centerYr{}, halfWinYr{}, amplitude{}; };

KnotWindow geodynamoKnotWindow(uint64_t magSeed, int64_t b, double revProp) {
    const double halfWin = 22'000.0 * (0.85 + 0.35 * revProp);
    const double center = geodynamoKnotTime(magSeed, b);
    if (geodynamoSlotPolarity(magSeed, b - 1) != geodynamoSlotPolarity(magSeed, b)) return {center, halfWin, 1.0};
    const double uExc = core::unit(core::hash(magSeed, uint64_t(b) * 3ULL + 4ULL));
    const double excGate = heatSmooth01((0.35 * revProp - uExc) / 0.08);
    if (!(excGate > 0.0)) return {center, 0.0, 0.0};
    const double amp = excGate * (0.40 + 0.30 * core::unit(core::hash(magSeed, uint64_t(b) * 3ULL + 5ULL)));
    return {center, 0.65 * halfWin, amp};
}

} // namespace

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

    const double rc = mantle::CoreRadiusM, ric = std::clamp(innerCoreRadiusM, 0.0, rc);
    const double rc2 = rc * rc, ric2 = ric * ric, rc3 = rc2 * rc, ric3 = ric2 * ric;
    const double meanR2 = rc3 > ric3 ? 0.6 * (rc3 * rc2 - ric3 * ric2) / (rc3 - ric3) : rc2;
    constexpr double InvAdiabat2 = 1.0 / (6.34e6 * 6.34e6);
    // Superadiabatic thermal + latent/compositional Carnot work (Driscoll & Bercovici 2014 Eq. 20; Nimmo 2015).
    const double netThermalPower = -core::exact::expm1(-std::max(0.0, rc2 - meanR2) * InvAdiabat2) * (qCmbWatts - qAdiabatWatts);
    const double latentCarnot = -core::exact::expm1(-std::max(0.0, rc2 - ric2) * InvAdiabat2);
    const double gravEnergyPerKg = (2.0 * std::numbers::pi / 3.0) * 6.67430e-11 * 600.0 * std::max(0.0, meanR2 - ric2);
    const double totalPower = std::max(0.0, netThermalPower + std::max(0.0, dInnerCoreMassKgS) * (gravEnergyPerKg + latentCarnot * 750.0e3));
    out.dynamoPowerWatts = totalPower;
    if (!(totalPower > 0.0)) return out;

    // Christensen & Aubert (2006) buoyancy-power scaling (~1 TW -> ~35 uT surface dipole).
    const double baseDipole = 35.0 * core::exact::cbrt(totalPower / 1.0e12) * std::sqrt(std::clamp(1.0 - ric / rc, 0.0, 1.0));
    out.unreversedDipoleMicroT = baseDipole;

    // O(1) deterministic polarity chrons & smooth low-dipole reversal/excursion windows.
    const uint64_t magSeed = geodynamoSeed(seed);
    const double revProp = geodynamoRevProp(out.supercriticality);
    const double t = std::isfinite(timeYears) ? timeYears : 0.0;
    int64_t k = int64_t(std::floor(t / ChronSlotYr));
    while (geodynamoKnotTime(magSeed, k) > t) --k;
    while (geodynamoKnotTime(magSeed, k + 1) <= t) ++k;
    out.magneticPolarity = geodynamoSlotPolarity(magSeed, k);
    double rev = 0.0;
    for (int64_t b : {k, k + 1}) {
        const KnotWindow w = geodynamoKnotWindow(magSeed, b, revProp);
        const double dt = std::abs(t - w.centerYr);
        if (w.halfWinYr > 0.0 && dt < w.halfWinYr)
            rev = std::max(rev, w.amplitude * 0.5 * (1.0 + core::exact::cos(std::numbers::pi * dt / w.halfWinYr)));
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
    // Chapman-Ferraro balance: R_mp / R_p = 10 * (B / 30 uT)^(1/3) * (P_sw / P_sw0)^(-1/6) (Gunell et al. 2018).
    return std::max(1.0, 10.0 * core::exact::cbrt(b / 30.0) * core::exact::pow(std::max(1.0e-3, solarWindPressureRatio), -1.0 / 6.0));
}
NonThermalEscapeExposure nonThermalEscapeExposure(double magneticFieldMicroT, double solarWindPressureRatio) {
    const double x = std::clamp(1.0 / std::max(1.0, magnetopauseStandoffRp(magneticFieldMicroT, solarWindPressureRatio)), 0.0, 1.0);
    const double pickup = x * x, polarCusp = 1.6 * (1.0 - x) * (1.0 - std::sqrt(std::max(0.0, 1.0 - x))) * (1.0 + 2.0 * x);
    return {pickup, polarCusp, pickup + polarCusp};
}

double meanNonThermalEscapeExposure(uint64_t seed, double startAgeYears, double endAgeYears,
                                    double unreversedDipoleMicroT, double supercriticality,
                                    double solarWindPressureRatio) {
    const double baseExp = nonThermalEscapeExposure(unreversedDipoleMicroT, solarWindPressureRatio).total;
    if (!(unreversedDipoleMicroT > 0.0) || !(endAgeYears > startAgeYears)
        || !std::isfinite(startAgeYears) || !std::isfinite(endAgeYears)) return baseExp;
    const uint64_t magSeed = geodynamoSeed(seed);
    const double revProp = geodynamoRevProp(supercriticality);
    const double maxHalfWin = 22'000.0 * (0.85 + 0.35 * revProp);
    const int64_t kMin = int64_t(std::floor((startAgeYears - maxHalfWin) / ChronSlotYr)) - 1;
    const int64_t kMax = int64_t(std::floor((endAgeYears + maxHalfWin) / ChronSlotYr)) + 1;
    double extraIntegral = 0.0;
    for (int64_t b = kMin; b <= kMax; ++b) {
        const KnotWindow w = geodynamoKnotWindow(magSeed, b, revProp);
        if (!(w.halfWinYr > 0.0) || !(w.amplitude > 0.0)) continue;
        const double lo = std::max(startAgeYears, w.centerYr - w.halfWinYr), hi = std::min(endAgeYears, w.centerYr + w.halfWinYr);
        if (!(hi > lo)) continue;
        constexpr int QuadPts = 16;
        const double step = (hi - lo) / double(QuadPts);
        double sumDelta = 0.0;
        for (int q = 0; q < QuadPts; ++q) {
            const double dt = std::abs((lo + (double(q) + 0.5) * step) - w.centerYr);
            const double rev = std::clamp(w.amplitude * 0.5 * (1.0 + core::exact::cos(std::numbers::pi * dt / w.halfWinYr)), 0.0, 1.0);
            sumDelta += nonThermalEscapeExposure(unreversedDipoleMicroT * (1.0 - 0.82 * rev), solarWindPressureRatio).total - baseExp;
        }
        extraIntegral += sumDelta * step;
    }
    return baseExp + extraIntegral / (endAgeYears - startAgeYears);
}

void updateSnowballState(Planet& planet, double freezeK) {
    const bool hasWater = planet.ocean.surfaceWater > 0.0 || planet.ledger.iceSheetWater > 0.0;
    if (!planet.state.magmaOceanClosed || !hasWater) { planet.state.snowballActive = false; return; }
    const double tSurf = planet.climate.surfaceKelvin;
    // Ice-albedo Snowball hysteresis (Hoffman et al. 1998; Pierrehumbert 2004).
    if (!planet.state.snowballActive && tSurf <= freezeK - 21.0 && planet.state.bondAlbedo >= 0.45) {
        planet.state.snowballActive = true; planet.state.capCarbonatePulseM = 0.0;
    } else if (planet.state.snowballActive && tSurf >= freezeK - 5.0) {
        planet.state.snowballActive = false;
    }
}

double incidentShortwaveWm2(double age) {
    const astronomy::DeepTime sky = astronomy::deepTimeAt(age);
    const double orbit = sky.earthOrbitAxis > 0.0 ? sky.earthOrbitAxis : astronomy::EarthOrbitAxis;
    return sky.luminosity / (16.0 * std::numbers::pi * orbit * orbit);
}
double absorbedShortwave(double age, double albedo) { return (1.0 - std::clamp(albedo, 0.0, 0.99)) * incidentShortwaveWm2(age); }
double bseRadiogenicFlux(double age) { return 0.039 * mantle::radiogenicHeatAt(age); } // ~20 TW at present (Turcotte & Schubert 2014)
double planetTropopauseKelvin(const Planet& planet) { return radiation::radiativeSkinKelvin(absorbedShortwave(planet.time, planet.state.bondAlbedo)); }
void updateSurfaceBoilingPoint(Planet& planet) {
    const auto b = radiation::surfaceBoilingPoint(dryGases(planet), vaporWaterVolume(planet) * WaterToColumnMass);
    planet.state.surfacePressurePa = b.surfacePressurePa; planet.state.boilingKelvin = b.boilingKelvin;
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
    prof.peakMantleAnomaly = planet.mantle.temp.empty() ? 0.0 : double(*std::max_element(planet.mantle.temp.begin(), planet.mantle.temp.end()));
    if (!planet.crust.felsic.empty()) {
        double felsicM3 = 0.0;
        for (double v : planet.crust.felsic) felsicM3 += v;
        if (planet.crust.sediment.size() == planet.crust.felsic.size()) for (double v : planet.crust.sediment) felsicM3 += v;
        prof.crustalRadShare = 0.38 * std::clamp(felsicM3 / 7.0e18, 0.0, 1.0); // ~35 km x 40% Earth surface
    } else {
        prof.crustalRadShare = 0.38 * std::clamp(planet.state.felsicMaturity, 0.0, 1.0);
    }
    const bool hasGrid = planet.grid && !planet.topography.elevation.empty() && planet.topography.elevation.size() == size_t(planet.grid->cells);
    if (!hasGrid) {
        const bool wet = planet.ocean.surfaceWater > 0.0 || planet.ledger.iceSheetWater > 0.0;
        const double m = planet.state.magmaOceanClosed ? 0.0 : 1.0, bin = 1.0 / double(radiation::HeatContext::AlbedoBins), solidBin = (1.0 - m) * bin;
        for (size_t b = 0; b < radiation::HeatContext::AlbedoBins; ++b) {
            prof.oceanShare[b] = wet ? solidBin : 0.0; prof.basaltShare[b] = wet ? 0.0 : solidBin;
            prof.felsicShare[b] = 0.0; prof.magmaShare[b] = m * bin;
        }
        return prof;
    }
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const bool hasWet = planet.ocean.surfaceWater > 0.0 && planet.ocean.oceanWet.size() == n;
    const bool hasMagma = planet.crust.magmaShare.size() == n, hasFelsic = planet.crust.felsic.size() == n, hasSed = planet.crust.sediment.size() == n;
    double totalArea = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double a = grid.area[i];
        totalArea += a;
        const double m = hasMagma ? std::clamp(double(planet.crust.magmaShare[i]), 0.0, 1.0) : (planet.state.magmaOceanClosed ? 0.0 : 1.0);
        const size_t bin = std::min(radiation::HeatContext::AlbedoBins - 1,
            size_t(std::clamp(std::abs(grid.centre[i].z), 0.0, 0.999999) * double(radiation::HeatContext::AlbedoBins)));
        prof.magmaShare[bin] += a * m;
        const double solidArea = a * (1.0 - m);
        if (hasWet && planet.ocean.oceanWet[i] != 0) {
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
            prof.oceanShare[b] *= invA; prof.basaltShare[b] *= invA; prof.felsicShare[b] *= invA; prof.magmaShare[b] *= invA;
        }
    }
    return prof;
}

} // namespace derivean::planet
