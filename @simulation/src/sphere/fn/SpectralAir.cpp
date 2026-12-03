// Cohesive spectral atmosphere integrator and coupling of the air column to its ocean/water stores (713 lines).
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/PlanetWater.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Exact.hpp"

#include "astronomy/fn/DeepTime.hpp"
#include "astronomy/fn/Place.hpp"
#include "astronomy/fn/Sky.hpp"
#include "core/fn/Noise.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "sphere/constant/Weather.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "spectral/fn/SpectralBasis.hpp"
#include "sphere/fn/StormSystems.hpp"
#include "sphere/fn/WeatherGrid.hpp"
#include "sphere/fn/WeatherTransport.hpp"
#include "sphere/fn/WeatherWater.hpp"
#include "sphere/type/SphereRiverWater.hpp"
#include <algorithm>
#include <utility>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double AlbedoOcean = 0.08;
constexpr double AlbedoLand = 0.25;
// Truncation-independent biharmonic damping time at the shortest resolved wave (~8 hours).
constexpr double ShortestWaveDampSec = 8.0 * 3600.0;
// First-order tangent-plane departure projected back onto S². Reuses precomputed trig to avoid 4 calls/cell.
void departureLatLon(double sinL, double cosL, double sinO, double cosO,
                     double u, double v, double dt, double& outLat, double& outLon) {
    const geometry::Vec3 p{cosL * cosO, cosL * sinO, sinL};
    const geometry::Vec3 east{-sinO, cosO, 0.0};
    const geometry::Vec3 north{-sinL * cosO, -sinL * sinO, cosL};
    const geometry::Vec3 disp = (east * (-u * dt) + north * (-v * dt)) * (1.0 / geometry::PlanetRadius);
    const geometry::Vec3 dep = normalized(p + disp);
    outLat = core::approx::asin(std::clamp(dep.z, -1.0, 1.0));
    outLon = core::approx::atan2(dep.y, dep.x);
}

struct AirStepWorkspace {
    spectral::SpectralWorkspace ws;
    std::vector<double> psiRe, psiIm;
    std::vector<double> seaTemp, zonalSeaTemp, zonalStream, zonalVort, zonalDTdLat;
    std::vector<double> nextVort, nextTemp, nextMoist, nextCloud, nextDust;
    std::vector<double> advMoist, vertMotionGrid;

    // Cached spectral hyperdamping and Rossby-Haurwitz phase rotation per (truncation, modes, dt, rotation).
    int cachedTruncation{-1};
    int cachedModes{-1};
    double cachedDt{-1.0};
    double cachedRotation{-1.0};
    std::vector<double> modeDamp, modeCos, modeSin;
};

} // namespace

SpectralAir makeSpectralAir(const planet::Planet& planet, int truncation) {
    SpectralAir air;
    air.basis = *spectral::sharedSpectralBasis(truncation);
    air.rotation = 2.0 * std::numbers::pi / astronomy::deepTimeAt(planet.time).siderealDay;
    air.volcanic.datumM = weatherDatum(planet);

    const spectral::SpectralBasis& b = air.basis;
    const size_t total = size_t(b.nLat) * size_t(b.nLon);
    air.orography.assign(total, 0.0);
    air.landMask.assign(total, 0.0);
    air.magma.assign(total, 0.0);
    air.seaSurfaceTemp.assign(total, 288.0);
    air.vorticity.assign(total, 0.0);
    air.stream.assign(total, 0.0);
    air.eastWind.assign(total, 0.0);
    air.northWind.assign(total, 0.0);
    air.temperature.assign(total, 288.0);
    air.moisture.assign(total, 15.0);
    air.snowpack.assign(total, 0.0);
    air.soilMoisture.assign(total, 0.0);
    air.surfaceWater.assign(total, 0.0);
    air.referencePressurePa = planet.state.surfacePressurePa;
    air.gas = radiation::airColumnGas({planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5});
    air.tropopauseKelvin = planetTropopauseKelvin(planet);
    air.pressure.assign(total, air.referencePressurePa);
    air.precipitation.assign(total, 0.0);
    air.cloudCover.assign(total, 0.3);
    air.dust.assign(total, 1e-8);

    projectWeatherSurface(air, planet);
    WeatherLakes lakes = projectWeatherLakes(air, planet);
    for (size_t i = 0; i < total; ++i) air.landMask[i] = std::max(air.landMask[i], lakes.cover[i]);
    const bool hasClimateTemp = planet.grid && planet.climate.temperature.size() == size_t(planet.grid->cells);
    int32_t climateHint = -1;
    for (int j = 0; j < b.nLat; ++j) {
        const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
        for (int i = 0; i < b.nLon; ++i) {
            const double lon = 2.0 * std::numbers::pi * double(i) / double(b.nLon);
            const geometry::Vec3 dir{cosL * core::exact::cos(lon), cosL * core::exact::sin(lon), sinL};
            const size_t idx = size_t(j) * size_t(b.nLon) + size_t(i);
            const double above = air.orography[idx];
            const double land = air.landMask[idx] - lakes.cover[idx];
            double defaultT = 0.0;
            if (hasClimateTemp) {
                climateHint = grid::locateCell(*planet.grid, dir, climateHint);
                defaultT = double(planet.climate.temperature[size_t(climateHint)]);
            } else {
                const double span = std::fma(std::clamp((planet.climate.surfaceKelvin - 288.0) / 80.0, 0.0, 1.0), -12.0, 32.0);
                defaultT = planet.climate.surfaceKelvin + span * (cosL * cosL - 2.0 / 3.0) - WeatherLapseRate * above;
            }
            const double oceanW = (planet.ocean.surfaceWater > 0.0 && air.seaSurfaceTemp.size() == total)
                ? std::clamp(1.0 - air.landMask[idx], 0.0, 1.0)
                : 0.0;
            const double t = oceanW > 0.0
                ? std::fma(oceanW, air.seaSurfaceTemp[idx] - defaultT, defaultT)
                : defaultT;
            air.temperature[idx] = t;

            // Break zonal symmetry with organic 3D spherical Rossby cyclones/anticyclones at baroclinic scale (l ~ 6..12).
            const uint64_t seed = planet.seed;
            const double eddyA = core::gradientNoise3(seed ^ 0x524F5353ULL, dir.x * 5.2, dir.y * 5.2, dir.z * 5.2);
            const double eddyB = core::gradientNoise3(seed ^ 0x524F5354ULL, dir.x * 9.5, dir.y * 9.5, dir.z * 9.5);
            const double eddyC = core::gradientNoise3(seed ^ 0x524F5355ULL, dir.x * 15.0, dir.y * 15.0, dir.z * 15.0);
            const double eddyMix = 0.55 * eddyA + 0.30 * eddyB + 0.15 * eddyC;

            // Patchy 3D convective clusters & oceanic subtropical gyres (NEVER uniform horizontal latitude bands!).
            const double latShift = 0.24 * eddyA;
            const double gyrePatch = std::clamp(0.5 - 1.1 * eddyB, 0.0, 1.0);
            const double subtropDry = core::exact::exp(-core::exact::pow((std::abs(sinL + latShift) - 0.44) / 0.22, 2.0)) * gyrePatch * (0.45 + 0.55 * (1.0 - 0.5 * air.landMask[idx]));
            const double mjoPatch = core::exact::pow(std::clamp(eddyB + 0.45, 0.0, 1.0), 1.8);
            const double itczMoist = core::exact::exp(-core::exact::pow((sinL + latShift) / 0.22, 2.0)) * mjoPatch;
            const double baseRh = (land > 0.5 ? 0.44 : 0.62) - 0.14 * subtropDry + 0.12 * itczMoist + 0.26 * eddyMix;
            air.moisture[idx] = std::clamp(baseRh, 0.16, 0.88) * vapourCapacity(t);
            if (planet.ocean.surfaceWater > 0.0 && land > 0.0) {
                air.snowpack[idx] = t < 273.15 ? land * std::clamp((273.15 - t) * 4.0, 0.0, 80.0) : 0.0;
                air.soilMoisture[idx] = land * std::clamp(baseRh * 90.0, 8.0, 120.0);
            }
            air.cloudCover[idx] = std::clamp(0.32 + 0.48 * eddyMix + 0.22 * itczMoist - 0.20 * subtropDry, 0.0, 1.0);

            // Seed lively mid-latitude westerly jets + closed-core Rossby cyclones & anticyclones (peak ~18-26 m/s).
            // Smooth Coriolis sign `tanh(sinL / 0.18)` vanishes cleanly at the equator (zero ±1 equatorial seam!).
            const double coriolisSign = core::exact::tanh(sinL / 0.18);
            const double midLat = core::exact::exp(-core::exact::pow((std::abs(sinL) - 0.62) / 0.24, 2.0));
            const double eddyEnvelope = 0.28 + 0.72 * core::exact::exp(-core::exact::pow((std::abs(sinL) - 0.55) / 0.34, 2.0));
            air.vorticity[idx] = coriolisSign * 2.8e-5 * ((std::abs(sinL) - 0.62) / 0.22) * midLat
                               + 2.8e-5 * eddyMix * eddyEnvelope;
        }
    }

    spectral::SpectralWorkspace ws;
    spectral::toSpectral(b, air.vorticity, air.zetaRe, air.zetaIm, &ws);
    std::vector<double> psiRe(static_cast<size_t>(b.modes)), psiIm(static_cast<size_t>(b.modes));
    for (int k = 0; k < b.modes; ++k) {
        psiRe[size_t(k)] = air.zetaRe[size_t(k)] * b.lapInv[size_t(k)];
        psiIm[size_t(k)] = air.zetaIm[size_t(k)] * b.lapInv[size_t(k)];
    }
    spectral::toGrid(b, psiRe, psiIm, air.stream, &ws);
    spectral::windFromStream(b, psiRe, psiIm, air.eastWind, air.northWind, &ws);

    // Initialize closed global hydrologic mass ledger across ocean, vapour, snowpack, surface water & soil (DREV-014).
    const double areaScale = (2.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius) / double(b.nLon);
    WaterCycleLedger ledger{};
    air.condensedReferenceKg = std::max(0.0, planet.ocean.surfaceWater) * physics::LiquidEquivalentDensity;
    for (int j = 0; j < b.nLat; ++j) {
        const double cellArea = b.weight[size_t(j)] * areaScale;
        for (int i = 0; i < b.nLon; ++i) {
            const size_t idx = size_t(j) * size_t(b.nLon) + size_t(i);
            ledger.vapourMassKg += air.moisture[idx] * cellArea;
            ledger.snowpackMassKg += air.snowpack[idx] * cellArea;
            ledger.surfaceMassKg += air.surfaceWater[idx] * cellArea;
            ledger.soilMassKg += air.soilMoisture[idx] * cellArea;
        }
    }
    const double uncondensed = vaporWaterVolume(planet) * physics::LiquidEquivalentDensity;
    const double running = planet.riverWater ? planet.riverWater->volumeM3 * physics::LiquidEquivalentDensity : 0.0;
    const double exchangeableLiquid = std::max(0.0, air.condensedReferenceKg - running);
    const double available = exchangeableLiquid + uncondensed;
    const double seeded = ledger.totalMassKg();
    if (seeded > available) {
        const double share = available / seeded;
        for (auto* field : {&air.moisture, &air.snowpack, &air.surfaceWater, &air.soilMoisture})
            for (double& amount : *field) amount *= share;
        ledger.vapourMassKg *= share;
        ledger.snowpackMassKg *= share;
        ledger.surfaceMassKg *= share;
        ledger.soilMassKg *= share;
    }
    const double active = ledger.totalMassKg();
    ledger.interiorMassKg = (rockWaterVolume(planet) + planet.ledger.iceSheetWater) * physics::LiquidEquivalentDensity;
    ledger.escapedMassKg = planet.ledger.escapedWater * physics::LiquidEquivalentDensity;
    ledger.uncondensedMassKg = std::max(0.0, uncondensed - active);
    ledger.oceanMassKg = std::max(0.0, exchangeableLiquid - std::max(0.0, active - uncondensed));
    ledger.riverMassKg = running;
    air.waterLedger = ledger;
    syncWeatherLakes(air, std::move(lakes));
    air.waterLedger.initialMassKg = air.waterLedger.totalMassKg();
    initStormSystems(air, planet);
    return air;
}

void syncSpectralAirSurface(SpectralAir& air, const planet::Planet& planet) {
    air.rotation = planet.mantle.omega;
    air.volcanic.datumM = weatherDatum(planet);
    const double pressureRatio = planet.state.surfacePressurePa / air.referencePressurePa;
    for (double& pressure : air.pressure) pressure *= pressureRatio;
    air.referencePressurePa = planet.state.surfacePressurePa;
    air.gas = radiation::airColumnGas({planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5});
    air.tropopauseKelvin = planetTropopauseKelvin(planet);
    projectWeatherSurface(air, planet);
    const GeologicalWaterTargets targets{
        (rockWaterVolume(planet) + planet.ledger.iceSheetWater) * physics::LiquidEquivalentDensity,
        std::max(0.0, planet.ocean.surfaceWater) * physics::LiquidEquivalentDensity,
        planet.riverWater ? planet.riverWater->volumeM3 * physics::LiquidEquivalentDensity : 0.0,
        planet.ledger.escapedWater * physics::LiquidEquivalentDensity,
    };
    syncWeatherLakes(air, projectWeatherLakes(air, planet), targets);
}

void stepSpectralAir(SpectralAir& air, const planet::Planet& planet, const astronomy::Instant& instant, double dt, core::Workers* workers) {
    const spectral::SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);

    static thread_local AirStepWorkspace tlsAirWs;
    auto& aws = tlsAirWs;

    // 1. Reuse streamfunction & winds already synced by makeSpectralAir / end of prior step (DREV-026).
    aws.psiRe.resize(size_t(b.modes));
    aws.psiIm.resize(size_t(b.modes));
    if (air.stream.size() != total || air.eastWind.size() != total || air.northWind.size() != total) {
        for (int k = 0; k < b.modes; ++k) {
            aws.psiRe[size_t(k)] = air.zetaRe[size_t(k)] * b.lapInv[size_t(k)];
            aws.psiIm[size_t(k)] = air.zetaIm[size_t(k)] * b.lapInv[size_t(k)];
        }
        spectral::toGrid(b, aws.psiRe, aws.psiIm, air.stream, &aws.ws);
        spectral::windFromStream(b, aws.psiRe, aws.psiIm, air.eastWind, air.northWind, &aws.ws);
    }

    // 2. Real S2 solar geometry & TOA irradiance (W/m², L / 4πr²) at `instant`.
    const astronomy::Sky sky = astronomy::skyAt(instant);
    const geometry::Vec3 sunDir = astronomy::sunDirection(sky);
    const double toaFlux = irradiance(sky);

    // 3. Semi-Lagrangian advection on S² + exact analytic β-effect, baroclinic eddies, fronts & moisture.
    aws.seaTemp.resize(total);
    aws.zonalSeaTemp.resize(size_t(nLat));
    aws.zonalStream.resize(size_t(nLat));
    aws.zonalVort.resize(size_t(nLat));
    for (int j = 0; j < nLat; ++j) {
        double sumT = 0.0, sumPsi = 0.0, sumZ = 0.0;
        for (int i = 0; i < nLon; ++i) {
            const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
            // Sea-level reduced potential temperature so mountain lapse cooling never fakes +17 hPa sea-level highs!
            const double tSea = air.temperature[idx] + WeatherLapseRate * air.orography[idx];
            aws.seaTemp[idx] = tSea;
            sumT += tSea;
            sumPsi += air.stream[idx];
            sumZ += air.vorticity[idx];
        }
        aws.zonalSeaTemp[size_t(j)] = sumT / double(nLon);
        aws.zonalStream[size_t(j)] = sumPsi / double(nLon);
        aws.zonalVort[size_t(j)] = sumZ / double(nLon);
    }

    aws.nextVort.resize(total);
    aws.nextTemp.resize(total);
    aws.nextMoist.resize(total);
    aws.nextCloud.resize(total);
    aws.nextDust.resize(total);
    transportVapourInto(air, dt, aws.advMoist);
    aws.vertMotionGrid.resize(total);
    if (air.snowpack.size() != total) air.snowpack.assign(total, 0.0);
    if (air.soilMoisture.size() != total) air.soilMoisture.assign(total, 0.0);
    if (air.surfaceWater.size() != total) air.surfaceWater.assign(total, 0.0);
    const double areaScale = (2.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius) / double(nLon);
    // Physical Earth Ekman spindown (~3.0 days) balanced against thermal-wind jet & baroclinic
    // instability forcing keeps synoptic winds in Earth's physical regime without procedural dominance.
    const double frictionRate = 1.0 / (3.0 * 86400.0);
    const double jetRelaxRate = 1.0 / (3.2 * 86400.0);
    const double eddyForceRate = 1.0 / (2.2 * 86400.0);
    const double pressureScale = air.referencePressurePa / StandardPressurePa;
    const double meanVaporKgM2 = air.waterLedger.vapourMassKg / (4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius);
    const auto refThermo = radiation::airPointThermodynamics(air.gas, std::max(1.0, air.referencePressurePa),
                                                  std::max(180.0, planet.climate.surfaceKelvin), std::max(0.0, meanVaporKgM2));
    const double scaleHeightM = std::clamp(refThermo.gasConstantJkgK * std::max(180.0, planet.climate.surfaceKelvin) / physics::Gravity,
                                           2500.0, 80'000.0);
    const double rhoAir = std::clamp(refThermo.densityKgM3, 0.05, 200.0);
    const double airCpJkgK = std::clamp(refThermo.heatCapacityJkgK, 600.0, 3000.0);
    // Effective grey greenhouse emissivity calibrated to the committed global thermal balance
    // (Stefan-Boltzmann radiative equilibrium: ε_eff σ T_surf^4 = (1 - α_B) S / 4 + q_geo).
    const double qGlobalSw = 0.25 * toaFlux * (1.0 - std::clamp(planet.state.bondAlbedo, 0.05, 0.90));
    const double qGeo = std::max(0.0, planet.state.mantleHeatFlux);
    const double tSurf2 = std::max(100.0, planet.climate.surfaceKelvin) * std::max(100.0, planet.climate.surfaceKelvin);
    const double epsEff = std::clamp((qGlobalSw + qGeo) / (radiation::StefanBoltzmann * tSurf2 * tSurf2), 0.015, 0.98);
    // Held & Hou (1980) Hadley latitude scaling with planetary rotation rate Ω.
    const double omegaRatio = std::max(1.0e-6, air.rotation) / 7.292115e-5;
    const double sinHadley = core::exact::sin(std::clamp((std::numbers::pi / 6.0) / std::sqrt(omegaRatio), 0.21, 1.25));
    const double driftPhase = air.timeSeconds * 1.4e-6;
    const double cosP = core::exact::cos(driftPhase), sinP = core::exact::sin(driftPhase);
    const uint64_t seed = planet.seed;
    const bool hasLonTrig = b.cosLon.size() == size_t(nLon) && b.sinLon.size() == size_t(nLon);

    // Precompute meridional zonal-mean temperature gradient ∂T_zonal/∂φ for thermal-wind jet balance.
    aws.zonalDTdLat.resize(size_t(nLat));
    for (int j = 0; j < nLat; ++j) {
        const int jm = std::max(0, j - 1);
        const int jp = std::min(nLat - 1, j + 1);
        const double dLat = std::max(1e-3, b.lat[size_t(jm)] - b.lat[size_t(jp)]);
        aws.zonalDTdLat[size_t(j)] = (aws.zonalSeaTemp[size_t(jm)] - aws.zonalSeaTemp[size_t(jp)]) / dLat;
    }

    const auto& seaTemp = aws.seaTemp;
    const auto& zonalSeaTemp = aws.zonalSeaTemp;
    const auto& zonalStream = aws.zonalStream;
    const auto& zonalVort = aws.zonalVort;
    const auto& zonalDTdLat = aws.zonalDTdLat;
    auto& nextVort = aws.nextVort;
    auto& nextTemp = aws.nextTemp;
    auto& nextMoist = aws.nextMoist;
    auto& nextCloud = aws.nextCloud;
    auto& nextDust = aws.nextDust;
    const auto& advMoist = aws.advMoist;
    auto& vertMotionGrid = aws.vertMotionGrid;

    const double jetCenter = std::clamp(sinHadley + 0.14, 0.35, 0.78);
    const double invHadleySubWidth = 1.0 / std::max(0.10, 0.42 * sinHadley);
    const double invItczWidth = 1.0 / std::max(0.10, 0.44 * sinHadley);
    const auto evalAdvectRows = [&](int beginJ, int endJ) {
        for (int j = beginJ; j < endJ; ++j) {
            const double lat = b.lat[size_t(j)], sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
            const double f = 2.0 * air.rotation * sinL;
            const double coriolisSign = core::approx::tanh(sinL / 0.18); // strictly smooth through 0 at equator!
            const int jm = std::max(0, j - 1);
            const int jp = std::min(nLat - 1, j + 1);
            const double dLatSpan = std::max(1e-3, std::abs(b.lat[size_t(jm)] - b.lat[size_t(jp)]));
            const double dTbarDLat = zonalDTdLat[size_t(j)];
            const double polewardCool = -coriolisSign * dTbarDLat;
            const double jetAmp = std::clamp(polewardCool / 28.0, -0.5, 2.5) * std::clamp(std::sqrt(omegaRatio), 0.4, 2.5);
            const double midArg = (std::abs(sinL) - jetCenter) / 0.24;
            const double midBand = core::approx::exp(-midArg * midArg);
            const double jetTarget = coriolisSign * 2.2e-5 * jetAmp * ((std::abs(sinL) - jetCenter) / 0.22) * midBand;
            const double hsArg = (std::abs(sinL) - sinHadley) * invHadleySubWidth;
            const double hadleySubBase = core::approx::exp(-hsArg * hsArg);
            const double itczArg = sinL * invItczWidth;
            const double itczLiftBase = core::approx::exp(-itczArg * itczArg);
            for (int i = 0; i < nLon; ++i) {
                const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
                const double lon = 2.0 * std::numbers::pi * double(i) / double(nLon);
                const double cLon = hasLonTrig ? b.cosLon[size_t(i)] : core::approx::cos(lon);
                const double sLon = hasLonTrig ? b.sinLon[size_t(i)] : core::approx::sin(lon);
                const geometry::Vec3 dir{cosL * cLon, cosL * sLon, sinL};
                double dLat = lat, dLon = lon;
                departureLatLon(sinL, cosL, sLon, cLon, air.eastWind[idx], air.northWind[idx], dt, dLat, dLon);
                const auto departureRows = weatherRows(b, dLat);
                const auto departureCols = weatherColumns(b, dLon);

                // Local horizontal potential-temperature gradient (K/rad) drives both thermal-wind
                // jet shear (Holton & Hakim 2012 §3.4) and Phillips/Eady baroclinic instability.
                const int im = (i + nLon - 1) % nLon;
                const int ip = (i + 1) % nLon;
                const double dTdx = (seaTemp[size_t(j) * size_t(nLon) + size_t(ip)]
                                   - seaTemp[size_t(j) * size_t(nLon) + size_t(im)]) / std::max(0.25, 2.0 * cosL * (2.0 * std::numbers::pi / double(nLon)));
                const double dTdy = (seaTemp[size_t(jm) * size_t(nLon) + size_t(i)]
                                   - seaTemp[size_t(jp) * size_t(nLon) + size_t(i)]) / dLatSpan;
                const double gradTMag = std::sqrt(dTdx * dTdx + dTdy * dTdy);

                // Semi-Lagrangian relative vorticity advection + stratified orographic PV using derived H(T).
                const double oroDep = sampleWeatherGrid(b, air.orography, departureRows, departureCols);
                const double oroPv = std::clamp(f * (oroDep - air.orography[idx]) / (6.0 * scaleHeightM), -5.0e-6, 5.0e-6);
                double zeta = sampleWeatherGrid(b, air.vorticity, departureRows, departureCols) + oroPv;

                // Resolved baroclinic instability (Phillips 1954; Stone 1978; Eady 1949):
                // vorticity generation scales directly with local horizontal thermal gradient ∇_H T
                // and Coriolis parameter f, with only a tiny symmetry-breaking seed perturbation.
                const double eadyScale = std::clamp((std::abs(f) / 1.0e-4) * (gradTMag / 25.0), 0.0, 2.5);
                const double baroThermal = -coriolisSign * 2.2e-5 * std::clamp(dTdx / 22.0, -1.5, 1.5) * (0.4 + 0.6 * eadyScale)
                                         - coriolisSign * 1.4e-5 * std::clamp((seaTemp[idx] - zonalSeaTemp[size_t(j)]) / 12.0, -1.5, 1.5);
                const geometry::Vec3 rDir{dir.x * cosP + dir.y * sinP, -dir.x * sinP + dir.y * cosP, dir.z};
                const double tinySeed = 3.0e-6 * eadyScale
                    * core::gradientNoise3(seed ^ 0x4241524FULL, rDir.x * 5.0, rDir.y * 5.0, rDir.z * 5.0);
                const double landShare = air.landMask[idx] - air.lakeCover[idx];
                const double drag = frictionRate * (1.0 + 0.65 * landShare + std::max(0.0, air.orography[idx]) / 4500.0);
                zeta += dt * (jetRelaxRate * (jetTarget - zeta)
                            + eddyForceRate * (baroThermal + tinySeed)
                            - drag * zeta);
                zeta = std::clamp(zeta, -5.8e-5, 5.8e-5);
                nextVort[idx] = zeta;

                // Radiative equilibrium temperature from Stefan-Boltzmann balance with real sea-ice
                // and continental snowpack albedo feedback (Budyko 1969; Perovich et al. 2002).
                const double cosZ = std::max(0.0, dot(dir, sunDir));
                const double seaIceFrac = (planet.ocean.surfaceWater > 0.0 && air.seaIce.size() == total)
                    ? std::clamp(air.seaIce[idx], 0.0, 1.0)
                    : 0.0;
                const double snowFrac = std::clamp(air.snowpack[idx] / 12.0, 0.0, 1.0);
                constexpr double AlbedoSeaIce = 0.64;
                constexpr double AlbedoSnow = 0.70;
                const double oceanAlbedo = std::fma(seaIceFrac, AlbedoSeaIce - AlbedoOcean, AlbedoOcean);
                const double landAlbedo = std::fma(snowFrac, AlbedoSnow - AlbedoLand, AlbedoLand);
                const double clampedLand = std::clamp(landShare, 0.0, 1.0);
                const double albedo = std::fma(clampedLand, landAlbedo - oceanAlbedo, oceanAlbedo);
                const bool hasVolcTau = air.volcanic.gridOpticalDepth.size() == total;
                const double volcanicTransmission = !hasVolcTau || cosZ <= 0.0 ? 1.0
                    : core::approx::exp(-air.volcanic.gridOpticalDepth[idx] / std::max(0.15, cosZ));
                const double volcanicRedistTrans = !hasVolcTau ? 1.0
                    : core::approx::exp(-air.volcanic.gridOpticalDepth[idx] / 0.5);
                // Beer-Lambert shortwave attenuation by dense volcanic ash & impact ejecta aerosol (Toon et al. 1997).
                const double excessDust = std::max(0.0, air.dust[idx] - 2.0e-6);
                const double aerosolTau = std::min(6.0, excessDust * 4.0e4);
                const double dustTrans = aerosolTau > 0.0 ? core::approx::exp(-0.55 * aerosolTau) : 1.0;
                // Effective local TOA Bond albedo (Donohoe & Battisti 2011; matches PlanetHeat::dynamicBondAlbedo)
                // so local-to-planetary shortwave scaling has zero clear-vs-Bond bias.
                const double alphaClearLocal = 0.045 + 0.88 * albedo;
                const double alphaCloudLocal = 0.32 + 0.48 * albedo;
                const double cloudClamped = std::clamp(air.cloudCover[idx], 0.0, 1.0);
                const double localBondAlbedo = std::fma(cloudClamped, alphaCloudLocal - alphaClearLocal, alphaClearLocal);
                const double absorbed = toaFlux * cosZ * (1.0 - localBondAlbedo) * volcanicTransmission * dustTrans;
                // Meridional + diurnal atmospheric heat redistribution blended into local Stefan-Boltzmann balance.
                // 0.65 + 0.525 * cos²(lat) has exact spherical area mean 1.0; aerosol attenuation applies to both
                // direct and redistributed shortwave so volcanic/impact winters are never bypassed.
                const double meridionalShare = std::clamp(0.45 + 0.25 * std::min(1.0, pressureScale), 0.35, 0.85);
                const double qRedist = qGlobalSw * (0.65 + 0.525 * cosL * cosL)
                                     * ((1.0 - localBondAlbedo) / std::max(0.15, 1.0 - planet.state.bondAlbedo))
                                     * volcanicRedistTrans * dustTrans;
                const double qLocal = std::fma(meridionalShare, qRedist - absorbed, absorbed) + qGeo;
                double radEq = std::sqrt(std::sqrt(std::max(1.0, qLocal / (epsEff * radiation::StefanBoltzmann))))
                             - WeatherLapseRate * air.orography[idx];
                // Active lava pools & magma-ocean fractures heat the overlying boundary layer.
                const double magmaHere = air.magma.size() == total ? std::clamp(air.magma[idx], 0.0, 1.0) : 0.0;
                if (magmaHere > 0.01) {
                    const double lavaAirTarget = std::max(radEq, std::min(planet.state.boilingKelvin + 60.0, 620.0));
                    radEq = std::fma(magmaHere, lavaAirTarget - radEq, radEq);
                }
                const double oceanW = (planet.ocean.surfaceWater > 0.0 && air.seaSurfaceTemp.size() == total)
                    ? std::clamp(1.0 - air.landMask[idx], 0.0, 1.0)
                    : 0.0;
                const double eqTemp = oceanW > 0.0
                    ? std::fma(0.65 * oceanW, air.seaSurfaceTemp[idx] - radEq, radEq)
                    : radEq;
                // Pressure-dependent atmospheric radiative relaxation timescale τ = c_p P / (g * 4 ε σ T³).
                const double tRef = std::max(180.0, air.temperature[idx]);
                const double atmRadTau = std::clamp(
                    (airCpJkgK * air.referencePressurePa) / (physics::Gravity * 4.0 * epsEff * radiation::StefanBoltzmann * tRef * tRef * tRef),
                    1.5 * 86400.0, 400.0 * 86400.0);
                const double oceanTau = std::max(atmRadTau, 25.0 * 86400.0);
                const double thermalTau = std::fma(clampedLand, atmRadTau - oceanTau, oceanTau);
                // The transported temperature uses a common datum. Restore this column's lapse
                // adjustment after advection so a slope does not advect the elevation correction.
                const double tAdv = sampleWeatherGrid(b, seaTemp, departureRows, departureCols) - WeatherLapseRate * air.orography[idx];
                const double tNow = tAdv + (eqTemp - tAdv) * -core::approx::expm1(-dt / thermalTau);
                nextTemp[idx] = tNow;

                const double frontStrength = std::clamp((gradTMag - 28.0) / 36.0, 0.0, 1.0);

                // Synoptic vertical motion from cyclonic baroclinic lifting, fronts, Held-Hou Hadley
                // circulation, orography, thermal buoyancy, and active lava-ocean steam plumes.
                const double zetaEddy = zeta - zonalVort[size_t(j)];
                const double cycLift = std::clamp((coriolisSign * zetaEddy) / 1.5e-5, -1.15, 1.15);
                const double tAnom = (tNow + WeatherLapseRate * air.orography[idx]) - zonalSeaTemp[size_t(j)];
                const double thermalLift = std::clamp(tAnom / 16.0, -0.5, 0.5) * (0.4 + 0.6 * landShare);
                const double hadleySub = hadleySubBase
                                       * std::clamp(0.75 - 0.50 * cycLift - 0.35 * thermalLift, 0.0, 1.0);
                const double itczLift = itczLiftBase
                                      * std::clamp(0.55 + 0.45 * thermalLift, 0.0, 1.0);
                const double oroLift = std::clamp((air.orography[idx] - oroDep) / 850.0, -1.0, 1.0);
                const double lavaPlumeLift = magmaHere > 0.01 ? 0.85 * magmaHere : 0.0;
                const double vertMotion = std::clamp(
                    0.96 * cycLift + 0.48 * frontStrength + 0.26 * itczLift - 0.24 * hadleySub
                    + 0.65 * oroLift + 0.32 * thermalLift + lavaPlumeLift,
                    -1.2, 1.4);
                vertMotionGrid[idx] = vertMotion;

                // True synoptic sea-level pressure from geostrophic eddy streamfunction & thermal anomaly.
                const double psiEddy = air.stream[idx] - zonalStream[size_t(j)];
                const double pEddyGeo = rhoAir * f * psiEddy * 0.18;
                const double pVortCore = -860.0 * cycLift;
                const double pThermal = -85.0 * tAnom;
                const double pSubtrop = 220.0 * hadleySub - 200.0 * itczLift;
                air.pressure[idx] = pressureScale * std::clamp(StandardPressurePa + pEddyGeo + pVortCore + pThermal + pSubtrop,
                                                               96500.0, 104200.0);

                // Carry semi-Lagrangian cloud & dust advection into the hydrologic pass below.
                nextCloud[idx] = sampleWeatherGrid(b, air.cloudCover, departureRows, departureCols);
                nextDust[idx] = sampleWeatherGrid(b, air.dust, departureRows, departureCols);
            }
        }
    };
    if (workers && nLat >= 16) workers->parallelFor(nLat, evalAdvectRows, 4);
    else evalAdvectRows(0, nLat);

    // 3b. Exchange water between each column and the reservoirs under it.
    double deltaOceanKg = 0.0, lakeMassKg = 0.0;
    double vapourMassKg = 0.0, snowMassKg = 0.0, surfaceMassKg = 0.0, soilMassKg = 0.0;
    constexpr double SoilCapKgM2 = 180.0;
    const double condenseFrac = -core::approx::expm1(-dt / 9000.0);
    const double runoffFrac = -core::approx::expm1(-dt / (3.0 * 86400.0));
    const double baseflowFrac = -core::approx::expm1(-dt / (14.0 * 86400.0));
    const double cloudGrowFrac = -core::approx::expm1(-dt / (9.0 * 3600.0));
    const double cloudDecayFrac = -core::approx::expm1(-dt / (13.0 * 3600.0));
    const double dustDryDecay = core::approx::exp(-dt / (4.0 * 86400.0));
    const bool hasOceanReturn = planet.ocean.surfaceWater > planet.hydrology.freshwaterVolume && air.waterLedger.oceanMassKg > 0.0;
    for (int j = 0; j < nLat; ++j) {
        const double cellArea = b.weight[size_t(j)] * areaScale;
        const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
        for (int i = 0; i < nLon; ++i) {
            const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
            const double cLon = hasLonTrig ? b.cosLon[size_t(i)] : core::approx::cos(2.0 * std::numbers::pi * double(i) / double(nLon));
            const double sLon = hasLonTrig ? b.sinLon[size_t(i)] : core::approx::sin(2.0 * std::numbers::pi * double(i) / double(nLon));
            const geometry::Vec3 uDir{cosL * cLon, cosL * sLon, sinL};
            const double tNow = nextTemp[idx];
            const double cap = vapourCapacity(tNow);
            const double ew = air.eastWind[idx], nw = air.northWind[idx];
            const double speed = std::sqrt(ew * ew + nw * nw);
            const double evapSpd = std::min(speed, 16.0);
            const double vertMotion = vertMotionGrid[idx];
            const double oceanShare = std::clamp(1.0 - air.landMask[idx], 0.0, 1.0);
            const double lakeShare = air.lakeCover[idx];
            const double landShare = air.landMask[idx] - lakeShare;

            double m = advMoist[idx];
            double snow = air.snowpack[idx];
            double soil = air.soilMoisture[idx];
            double surf = air.surfaceWater[idx];

            double& lake = air.lakeWaterKg[idx];
            const double magmaHere = air.magma.size() == total ? std::clamp(air.magma[idx], 0.0, 1.0) : 0.0;
            const double waterDemand = 0.90e-6 * (4.8 + 0.35 * evapSpd) * std::max(0.0, 0.87 * cap - m) * dt;
            // Lava-pool ocean/lake boiling steam plume: hydrothermal vaporization at active lava-water
            // contacts draws strictly from local liquid stock (conserving WaterCycleLedger exactly).
            const double lavaSteamDemand = magmaHere > 0.01 ? magmaHere * 1.2e-4 * dt : 0.0; // up to ~0.43 mm/h regional steam plume
            if (planet.ocean.surfaceWater > 0.0 && oceanShare > 0.0) {
                const double iceLid = (air.seaIce.size() == total) ? (1.0 - 0.90 * std::clamp(air.seaIce[idx], 0.0, 1.0)) : 1.0;
                const double oceanEvap = std::min((waterDemand * iceLid + lavaSteamDemand) * oceanShare * cellArea,
                                                  std::max(0.0, air.waterLedger.oceanMassKg + deltaOceanKg));
                m += oceanEvap / cellArea;
                deltaOceanKg -= oceanEvap;
            }
            const double lakeEvap = std::min(lake, (waterDemand + lavaSteamDemand) * lakeShare * cellArea);
            m += lakeEvap / cellArea;
            lake -= lakeEvap;
            if (landShare > 0.0) {
                // Land evapotranspiration up to 100% RH (no artificial 54% RH ceiling), bounded by available moisture.
                const double potLand = landShare * 1.4e-7 * (3.0 + 0.35 * evapSpd) * std::max(0.0, cap - m) * dt;
                const double fromSurf = std::min(surf, potLand);
                surf -= fromSurf;
                m += fromSurf;
                const double fromSoil = std::min(soil, potLand - fromSurf);
                soil -= fromSoil;
                m += fromSoil;
            }

            // Conservative condensation (synoptic + storm core) drawn strictly from available column vapour `m`.
            const double onsetFrac = std::clamp(0.84 - 0.16 * std::max(0.0, vertMotion), 0.66, 0.88);
            const double onset = onsetFrac * cap;
            double condensed = 0.0;
            if (m > onset) {
                condensed = (m - onset) * condenseFrac;
            }
            if (!air.storms.empty() && m > condensed) {
                const StormContribution st = sampleStormSystems(air, uDir);
                if (st.precipMmH > 0.0) {
                    const double stormNeed = (st.precipMmH / 3600.0) * dt; // 1 mm/h == 1/3600 kg/m²/s
                    condensed += std::min(m - condensed, stormNeed);
                }
            }
            condensed = std::clamp(condensed, 0.0, m);
            m -= condensed;
            const double rain = dt > 0.0 ? condensed / (1000.0 * dt) : 0.0; // kg/m² -> m/s water depth
            air.precipitation[idx] = rain;

            // Each surface receives its share. Lakes use liquid equivalent for rain and snow.
            deltaOceanKg += condensed * oceanShare * cellArea;
            lake += condensed * lakeShare * cellArea;
            const double landPrecip = condensed * landShare;
            if (landPrecip > 0.0) {
                const double snowShare = std::clamp((275.15 - tNow) / 4.0, 0.0, 1.0);
                const double toSnow = landPrecip * snowShare;
                const double toLiquid = landPrecip - toSnow;
                snow += toSnow;
                const double soilRoom = std::max(0.0, SoilCapKgM2 * landShare - soil);
                const double infil = std::min(toLiquid * 0.65, soilRoom);
                soil += infil;
                surf += (toLiquid - infil);
            }

            // Degree-day snowmelt (Martinec 1975, ~3.5 mm/°C/day) transfers snowpack -> soil & surface runoff.
            if (snow > 0.0 && tNow > 273.15) {
                const double melt = std::min(snow, (tNow - 273.15) * (3.5 / 86400.0) * dt);
                snow -= melt;
                const double soilRoom = std::max(0.0, SoilCapKgM2 * landShare - soil);
                const double infil = std::min(melt * 0.55, soilRoom);
                soil += infil;
                surf += (melt - infil);
            }

            // River runoff & groundwater baseflow return excess land water to the ocean ONLY when
            // a marine ocean actually exists; on dry or endorheic ocean-free planets, retain runoff
            // locally on land instead of teleporting water into oceanMassKg.
            if (hasOceanReturn) {
                if (surf > 0.0) {
                    const double runoff = surf * runoffFrac;
                    surf -= runoff;
                    deltaOceanKg += runoff * cellArea;
                }
                if (soil > 40.0 * landShare) {
                    const double baseflow = (soil - 40.0 * landShare) * baseflowFrac;
                    soil -= baseflow;
                    deltaOceanKg += baseflow * cellArea;
                }
            }

            nextMoist[idx] = m;
            lakeMassKg += lake;
            air.snowpack[idx] = snow;
            air.soilMoisture[idx] = soil;
            air.surfaceWater[idx] = surf;
            vapourMassKg += m * cellArea;
            snowMassKg += snow * cellArea;
            surfaceMassKg += surf * cellArea;
            soilMassKg += soil * cellArea;

            const double rh = std::clamp(m / std::max(0.1, cap), 0.0, 1.0);
            const double rhCrit = std::clamp(0.55 - 0.28 * vertMotion, 0.32, 0.86);
            const double rhFull = std::max(rhCrit + 0.12, onsetFrac + 0.02);
            const double rawCov = std::clamp((rh - rhCrit) / (rhFull - rhCrit), 0.0, 1.0);
            const double rainBoost = std::clamp(rain * 3.6e6 * 0.22, 0.0, 0.50);
            const double steamPlumeBoost = (magmaHere > 0.01 && (oceanShare > 0.0 || lakeShare > 0.0))
                ? std::clamp(0.45 * magmaHere, 0.0, 0.45) : 0.0;
            const double cEq = std::clamp(core::approx::pow(rawCov, 1.08) + rainBoost + steamPlumeBoost, 0.0, 1.0);
            const double cAdv = nextCloud[idx];
            // Convective boiling steam plumes spin up cumulus cloud cover on ~30-minute convective
            // timescales rather than the 9-hour stratiform condensation timescale.
            double cFrac;
            if (cEq > cAdv) {
                if (steamPlumeBoost > 0.0) {
                    const double growTau = std::fma(std::clamp(magmaHere, 0.0, 1.0), 1800.0 - 9.0 * 3600.0, 9.0 * 3600.0);
                    cFrac = -core::approx::expm1(-dt / growTau);
                } else {
                    cFrac = cloudGrowFrac;
                }
            } else {
                cFrac = cloudDecayFrac;
            }
            nextCloud[idx] = std::clamp(cAdv + (cEq - cAdv) * cFrac, 0.0, 1.0);

            // Dust / sea-salt aerosol source & washout.
            double d = nextDust[idx];
            const double arid = landShare * std::max(0.0, 1.0 - rh * 1.4);
            if (arid > 0.1 && speed > 6.0) d += 1.5e-12 * arid * (speed - 6.0) * (speed - 6.0) * dt;
            d *= (rain > 0.0) ? (dustDryDecay * core::approx::exp(-dt * 600.0 * rain)) : dustDryDecay;
            nextDust[idx] = std::max(1e-9, d);
        }
    }
    air.waterLedger.oceanMassKg += deltaOceanKg;
    air.waterLedger.lakeMassKg = lakeMassKg;
    air.waterLedger.vapourMassKg = vapourMassKg;
    air.waterLedger.snowpackMassKg = snowMassKg;
    air.waterLedger.surfaceMassKg = surfaceMassKg;
    air.waterLedger.soilMassKg = soilMassKg;

    // 4. Transform vorticity back to spectral space & apply exact analytic Rossby-Haurwitz rotation exp(+i ω_R dt)
    //    together with exact analytic hyperdamping exp(-ν k⁴ dt) (unitary & unconditionally stable for all dt!).
    spectral::toSpectral(b, nextVort, air.zetaRe, air.zetaIm, &aws.ws);
    air.zetaRe[0] = 0.0;
    air.zetaIm[0] = 0.0;
    if (aws.cachedTruncation != b.truncation || aws.cachedModes != b.modes
        || aws.cachedDt != dt || aws.cachedRotation != air.rotation) {
        aws.cachedTruncation = b.truncation;
        aws.cachedModes = b.modes;
        aws.cachedDt = dt;
        aws.cachedRotation = air.rotation;
        aws.modeDamp.resize(size_t(b.modes));
        aws.modeCos.resize(size_t(b.modes));
        aws.modeSin.resize(size_t(b.modes));
        const double maxLapSq = !b.lapSq.empty() ? b.lapSq.back() : 1.0;
        const double hyperVisc = maxLapSq > 0.0 ? 1.0 / (ShortestWaveDampSec * maxLapSq) : 0.0;
        for (int k = 1; k < b.modes; ++k) {
            const int l = b.modeL[size_t(k)];
            const int m = b.modeM[size_t(k)];
            aws.modeDamp[size_t(k)] = core::exact::exp(-hyperVisc * b.lapSq[size_t(k)] * dt);
            if (m > 0 && l > 0) {
                const double theta = (2.0 * air.rotation * double(m) / double(l * (l + 1))) * dt;
                aws.modeCos[size_t(k)] = core::exact::cos(theta);
                aws.modeSin[size_t(k)] = core::exact::sin(theta);
            } else {
                aws.modeCos[size_t(k)] = 1.0;
                aws.modeSin[size_t(k)] = 0.0;
            }
        }
    }
    for (int k = 1; k < b.modes; ++k) {
        const double damp = aws.modeDamp[size_t(k)];
        const double re = air.zetaRe[size_t(k)] * damp;
        const double im = air.zetaIm[size_t(k)] * damp;
        const double c = aws.modeCos[size_t(k)];
        const double s = aws.modeSin[size_t(k)];
        air.zetaRe[size_t(k)] = re * c - im * s;
        air.zetaIm[size_t(k)] = re * s + im * c;
    }
    spectral::toGrid(b, air.zetaRe, air.zetaIm, air.vorticity, &aws.ws);
    // Refresh streamfunction and winds from the newly damped vorticity so queries never lag one step.
    for (int k = 0; k < b.modes; ++k) {
        aws.psiRe[size_t(k)] = air.zetaRe[size_t(k)] * b.lapInv[size_t(k)];
        aws.psiIm[size_t(k)] = air.zetaIm[size_t(k)] * b.lapInv[size_t(k)];
    }
    spectral::toGrid(b, aws.psiRe, aws.psiIm, air.stream, &aws.ws);
    spectral::windFromStream(b, aws.psiRe, aws.psiIm, air.eastWind, air.northWind, &aws.ws);
    air.temperature.swap(aws.nextTemp);
    air.moisture.swap(aws.nextMoist);
    air.cloudCover.swap(aws.nextCloud);
    air.dust.swap(aws.nextDust);
    stepStormSystems(air, planet, dt, instant.seconds + dt);
    air.timeSeconds += dt;
}

} // namespace derivean::sim
