#include "weather/fn/SpectralAirInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Noise.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "physics/constant/Earth.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/WeatherGrid.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::weather {
namespace {

constexpr double AlbedoOcean = 0.08;
constexpr double AlbedoLand = 0.25;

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

} // namespace

void advectSpectralAirRows(SpectralAir& air, const planet::Planet& planet, AirStepWorkspace& aws,
                           geometry::Vec3 sunDir, double toaFlux, double dt, core::Workers* workers) {
    const spectral::SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);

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
    auto& nextCloud = aws.nextCloud;
    auto& nextDust = aws.nextDust;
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
                // Effective local TOA Bond albedo (Donohoe & Battisti 2011; matches PlanetHeat::dynamicBondAlbedo).
                const double alphaClearLocal = 0.045 + 0.88 * albedo;
                const double alphaCloudLocal = 0.32 + 0.48 * albedo;
                const double cloudClamped = std::clamp(air.cloudCover[idx], 0.0, 1.0);
                const double localBondAlbedo = std::fma(cloudClamped, alphaCloudLocal - alphaClearLocal, alphaClearLocal);
                const double absorbed = toaFlux * cosZ * (1.0 - localBondAlbedo) * volcanicTransmission * dustTrans;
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
                const double tAdv = sampleWeatherGrid(b, seaTemp, departureRows, departureCols) - WeatherLapseRate * air.orography[idx];
                const double tNow = tAdv + (eqTemp - tAdv) * -core::approx::expm1(-dt / thermalTau);
                nextTemp[idx] = tNow;

                const double frontStrength = std::clamp((gradTMag - 28.0) / 36.0, 0.0, 1.0);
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

                nextCloud[idx] = sampleWeatherGrid(b, air.cloudCover, departureRows, departureCols);
                nextDust[idx] = sampleWeatherGrid(b, air.dust, departureRows, departureCols);
            }
        }
    };
    if (workers && nLat >= 16) workers->parallelFor(nLat, evalAdvectRows, 4);
    else evalAdvectRows(0, nLat);
}

} // namespace derivean::weather
