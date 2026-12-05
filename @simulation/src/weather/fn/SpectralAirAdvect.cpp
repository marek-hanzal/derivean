#include "weather/fn/SpectralAirInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Noise.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "ocean/fn/Ocean.hpp"
#include "physics/constant/Earth.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/WeatherGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::weather {
namespace {

constexpr double AlbedoOcean = 0.08;
constexpr double AlbedoLand = 0.25;
constexpr double AlbedoSeaIce = 0.64;
constexpr double AlbedoSnow = 0.70;

// First-order tangent-plane departure projected onto S² in the orthonormal local frame (p, east, north):
// |p + east*dx + north*dy|² == 1 + dx² + dy², and Δλ = atan2(dx, cosL - sinL*dy) without Vec3 trig.
inline void departureLatDeltaLon(double sinL, double cosL, double u, double v, double negDtOverR,
                                 double& outLat, double& outDepZ, double& outDeltaLon) {
    const double dx = u * negDtOverR, dy = v * negDtOverR;
    const double invLen = 1.0 / std::sqrt(1.0 + dx * dx + dy * dy);
    const double depZ = std::clamp((sinL + cosL * dy) * invLen, -1.0, 1.0);
    outDepZ = depZ;
    outLat = core::approx::asin(depZ);
    outDeltaLon = core::approx::atan2(dx, cosL - sinL * dy);
}

} // namespace

void advectSpectralAirRows(SpectralAir& air, const SpectralAirContext& ctx, AirStepWorkspace& aws,
                           geometry::Vec3 sunDir, double toaFlux, double dt, core::Workers* workers) {
    const spectral::SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);
    ensureBasisCaches(b, aws);

    // Physical Earth Ekman spindown (~3.0 days) balanced against thermal-wind jet & baroclinic forcing.
    constexpr double frictionRate = 1.0 / (3.0 * 86400.0), jetRelaxRate = 1.0 / (3.2 * 86400.0), eddyForceRate = 1.0 / (2.2 * 86400.0);
    const double pressureScale = air.referencePressurePa / StandardPressurePa;
    const double meanVaporKgM2 = air.waterLedger.vapourMassKg / (4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius);
    const auto refThermo = radiation::airPointThermodynamics(air.gas, std::max(1.0, air.referencePressurePa),
                                                             std::max(180.0, ctx.climate.surfaceKelvin), std::max(0.0, meanVaporKgM2));
    const double scaleHeightM = std::clamp(refThermo.gasConstantJkgK * std::max(180.0, ctx.climate.surfaceKelvin) / physics::Gravity, 2500.0, 80'000.0);
    const double invScaleHeight6 = 1.0 / (6.0 * scaleHeightM);
    const double rhoAir = std::clamp(refThermo.densityKgM3, 0.05, 200.0), airCpJkgK = std::clamp(refThermo.heatCapacityJkgK, 600.0, 3000.0);
    const double qGlobalSw = 0.25 * toaFlux * (1.0 - std::clamp(ctx.bondAlbedo, 0.05, 0.90)), qGeo = std::max(0.0, ctx.mantleHeatFlux);
    const double tSurf2 = std::max(100.0, ctx.climate.surfaceKelvin) * std::max(100.0, ctx.climate.surfaceKelvin);
    const double epsEff = std::clamp((qGlobalSw + qGeo) / (radiation::StefanBoltzmann * tSurf2 * tSurf2), 0.015, 0.98);
    const double invEpsSigma = 1.0 / (epsEff * radiation::StefanBoltzmann), invOneMinusBond = 1.0 / std::max(0.15, 1.0 - ctx.bondAlbedo);
    const double atmRadTauNum = (airCpJkgK * air.referencePressurePa) / (physics::Gravity * 4.0 * epsEff * radiation::StefanBoltzmann);
    const double meridionalShare = std::clamp(0.45 + 0.25 * std::min(1.0, pressureScale), 0.35, 0.85);
    // Held & Hou (1980) Eqs. 16-17 Hadley latitude scaling φ_H.
    const double sqrtOmegaScale = std::clamp(std::sqrt(std::max(1.0e-6, air.rotation) / 7.292115e-5), 0.4, 2.5);
    const double sinHadley = core::exact::sin(ocean::hadleyLatitudeRad(air.rotation));
    const double driftPhase = air.timeSeconds * 1.4e-6;
    const double cosP = core::exact::cos(driftPhase), sinP = core::exact::sin(driftPhase);
    const uint64_t baroSeed = ctx.seed ^ 0x4241524FULL;
    const double negDtOverR = -dt / geometry::PlanetRadius;
    const double dLonRad = (2.0 * std::numbers::pi) / double(nLon), invDLonRad = double(nLon) / (2.0 * std::numbers::pi);
    const double lavaTargetCap = std::min(ctx.boilingKelvin + 60.0, 620.0);

    aws.zonalDTdLat.resize(size_t(nLat));
    for (int j = 0; j < nLat; ++j) {
        const int jm = std::max(0, j - 1), jp = std::min(nLat - 1, j + 1);
        aws.zonalDTdLat[size_t(j)] = (aws.zonalSeaTemp[size_t(jm)] - aws.zonalSeaTemp[size_t(jp)])
            / std::max(1e-3, b.lat[size_t(jm)] - b.lat[size_t(jp)]);
    }

    const double oroPoleN = weatherRowMean(b, air.orography, 0);
    const double oroPoleS = weatherRowMean(b, air.orography, size_t(nLat - 1));
    const double vortPoleN = aws.zonalVort.front(), vortPoleS = aws.zonalVort.back();
    const double seaTempPoleN = aws.zonalSeaTemp.front(), seaTempPoleS = aws.zonalSeaTemp.back();
    const double cloudPoleN = weatherRowMean(b, air.cloudCover, 0);
    const double cloudPoleS = weatherRowMean(b, air.cloudCover, size_t(nLat - 1));
    const double dustPoleN = weatherRowMean(b, air.dust, 0);
    const double dustPoleS = weatherRowMean(b, air.dust, size_t(nLat - 1));

    const bool useBasisLon = b.cosLon.size() == size_t(nLon) && b.sinLon.size() == size_t(nLon);
    const double* __restrict cosLonPtr = useBasisLon ? b.cosLon.data() : aws.fallbackCosLon.data();
    const double* __restrict sinLonPtr = useBasisLon ? b.sinLon.data() : aws.fallbackSinLon.data();
    const double* __restrict invDLatPtr = aws.invDLatBand.data(), * __restrict oroPtr = air.orography.data();
    const double* __restrict vortPtr = air.vorticity.data(), * __restrict seaTempPtr = aws.seaTemp.data();
    const double* __restrict cloudPtr = air.cloudCover.data(), * __restrict dustPtr = air.dust.data();
    const double* __restrict eastPtr = air.eastWind.data(), * __restrict northPtr = air.northWind.data();
    const double* __restrict landPtr = air.landMask.data(), * __restrict lakePtr = air.lakeCover.data();
    const double* __restrict snowPtr = air.snowpack.data(), * __restrict tempPtr = air.temperature.data();
    const double* __restrict streamPtr = air.stream.data();
    const double* __restrict seaIcePtr = ctx.ocean.surfaceWater > 0.0 ? activeGridPtr(air.seaIce, total, 0.0) : nullptr;
    const double* __restrict volcPtr = activeGridPtr(air.volcanic.gridOpticalDepth, total, 0.0);
    const double* __restrict dustTransPtr = activeGridPtr(air.dust, total, 2.0e-6);
    const double* __restrict magmaPtr = activeGridPtr(air.magma, total, 0.01);
    const double* __restrict sstPtr = (ctx.ocean.surfaceWater > 0.0 && air.seaSurfaceTemp.size() == total) ? air.seaSurfaceTemp.data() : nullptr;
    const bool hasAerosol = volcPtr != nullptr || dustTransPtr != nullptr;
    double* __restrict nextVortPtr = aws.nextVort.data(), * __restrict nextTempPtr = aws.nextTemp.data();
    double* __restrict nextCloudPtr = aws.nextCloud.data(), * __restrict nextDustPtr = aws.nextDust.data();
    double* __restrict vertMotionPtr = aws.vertMotionGrid.data(), * __restrict pressPtr = air.pressure.data();

    const double jetCenter = std::min(0.90, sinHadley + 0.14);
    const double invHadleySubWidth = 1.0 / std::max(0.10, 0.42 * sinHadley);
    const double invItczWidth = 1.0 / std::max(0.10, 0.44 * sinHadley);
    const auto evalAdvectRows = [&](int beginJ, int endJ) {
        std::array<double, 256 * 4> rowBufStack;
        std::vector<double> rowBufHeap;
        double* rowBuf = nLon <= 256 ? rowBufStack.data() : (rowBufHeap.resize(size_t(nLon) * 4), rowBufHeap.data());
        double* __restrict rowNoise = rowBuf, * __restrict rowOroDep = rowBuf + nLon;
        double* __restrict rowVortAdv = rowBuf + nLon * 2, * __restrict rowSeaTempAdv = rowBuf + nLon * 3;

        for (int j = beginJ; j < endJ; ++j) {
            const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
            const double f = 2.0 * air.rotation * sinL, absFOver1e4 = std::abs(f) * 1.0e4;
            const double coriolisSign = core::approx::tanh(sinL * (1.0 / 0.18));
            const int jm = std::max(0, j - 1), jp = std::min(nLat - 1, j + 1);
            const double invDLatSpan = 1.0 / std::max(1e-3, std::abs(b.lat[size_t(jm)] - b.lat[size_t(jp)]));
            const double inv2CosDx = 1.0 / (2.0 * std::max(0.25, cosL) * dLonRad);
            const double jetAmp = std::clamp((-coriolisSign * aws.zonalDTdLat[size_t(j)]) * (1.0 / 28.0), -0.5, 2.5) * sqrtOmegaScale;
            const double midArg = (std::abs(sinL) - jetCenter) * (1.0 / 0.24);
            const double jetTarget = coriolisSign * 2.2e-5 * jetAmp * ((std::abs(sinL) - jetCenter) * (1.0 / 0.22)) * core::approx::exp(-midArg * midArg);
            const double hsArg = (std::abs(sinL) - sinHadley) * invHadleySubWidth;
            const double hadleySubBase = core::approx::exp(-hsArg * hsArg);
            const double itczArg = sinL * invItczWidth;
            const double itczLiftBase = core::approx::exp(-itczArg * itczArg);
            const double qRedistBase = qGlobalSw * (0.65 + 0.525 * cosL * cosL) * invOneMinusBond;
            const double rowZonalT = aws.zonalSeaTemp[size_t(j)];
            const double rowZonalPsi = aws.zonalStream[size_t(j)], rowZonalVort = aws.zonalVort[size_t(j)];
            const size_t rowOff = size_t(j) * size_t(nLon);
            const size_t rowMOff = size_t(jm) * size_t(nLon), rowPOff = size_t(jp) * size_t(nLon);
            const double sunX = cosL * sunDir.x, sunY = cosL * sunDir.y, sunZ = sinL * sunDir.z;

            // Pass 1: baroclinic seed noise.
            const double nz = sinL * 5.0, c5 = cosL * 5.0;
            for (int i = 0; i < nLon; ++i) {
                const double cx = c5 * cosLonPtr[i], cy = c5 * sinLonPtr[i];
                rowNoise[i] = core::gradientNoise3(baroSeed, cx * cosP + cy * sinP, -cx * sinP + cy * cosP, nz);
            }

            // Pass 2: semi-Lagrangian departure & 5-field stencil gather (isolated from radiative/forcing registers).
            for (int i = 0; i < nLon; ++i) {
                const size_t idx = rowOff + size_t(i);
                double dLat = 0.0, depZ = 0.0, dLambda = 0.0;
                departureLatDeltaLon(sinL, cosL, eastPtr[idx], northPtr[idx], negDtOverR, dLat, depZ, dLambda);
                const WeatherStencil st = makeWeatherStencil(
                    size_t(nLon),
                    weatherRowsHint(b, dLat, depZ, invDLatPtr, j),
                    weatherColumnsFromIndex(size_t(nLon), double(i) + dLambda * invDLonRad));
                rowOroDep[i] = sampleWeatherStencil(oroPtr, st, oroPoleN, oroPoleS);
                rowVortAdv[i] = sampleWeatherStencil(vortPtr, st, vortPoleN, vortPoleS);
                rowSeaTempAdv[i] = sampleWeatherStencil(seaTempPtr, st, seaTempPoleN, seaTempPoleS);
                nextCloudPtr[idx] = sampleWeatherStencil(cloudPtr, st, cloudPoleN, cloudPoleS);
                nextDustPtr[idx] = sampleWeatherStencil(dustPtr, st, dustPoleN, dustPoleS);
            }

            // Pass 3: local baroclinic forcing, radiation, temperature relaxation, lift, and pressure.
            const auto runLocalRow = [&](auto aerosolTag) {
                constexpr bool Aerosol = decltype(aerosolTag)::value;
                for (int i = 0; i < nLon; ++i) {
                    const size_t idx = rowOff + size_t(i);
                    const int im = i > 0 ? i - 1 : nLon - 1, ip = i + 1 < nLon ? i + 1 : 0;
                    const double dTdx = (seaTempPtr[rowOff + size_t(ip)] - seaTempPtr[rowOff + size_t(im)]) * inv2CosDx;
                    const double dTdy = (seaTempPtr[rowMOff + size_t(i)] - seaTempPtr[rowPOff + size_t(i)]) * invDLatSpan;
                    const double gradTMag = std::sqrt(dTdx * dTdx + dTdy * dTdy);

                    const double oroHere = oroPtr[idx], oroDep = rowOroDep[i];
                    const double oroPv = std::clamp(f * (oroDep - oroHere) * invScaleHeight6, -5.0e-6, 5.0e-6);
                    double zeta = rowVortAdv[i] + oroPv;
                    const double eadyScale = std::clamp(absFOver1e4 * (gradTMag * 0.04), 0.0, 2.5);
                    const double baroThermal = -coriolisSign * 2.2e-5 * std::clamp(dTdx * (1.0 / 22.0), -1.5, 1.5) * (0.4 + 0.6 * eadyScale)
                                             - coriolisSign * 1.4e-5 * std::clamp((seaTempPtr[idx] - rowZonalT) * (1.0 / 12.0), -1.5, 1.5);
                    const double landMaskHere = landPtr[idx], landShare = landMaskHere - lakePtr[idx];
                    const double drag = frictionRate * (1.0 + 0.65 * landShare + std::max(0.0, oroHere) * (1.0 / 4500.0));
                    zeta = std::clamp(zeta + dt * (jetRelaxRate * (jetTarget - zeta)
                        + eddyForceRate * (baroThermal + 3.0e-6 * eadyScale * rowNoise[i]) - drag * zeta), -5.8e-5, 5.8e-5);
                    nextVortPtr[idx] = zeta;

                    const double cosZ = std::max(0.0, sunX * cosLonPtr[i] + sunY * sinLonPtr[i] + sunZ);
                    const double seaIceFrac = seaIcePtr ? std::clamp(seaIcePtr[idx], 0.0, 1.0) : 0.0;
                    const double snowFrac = std::clamp(snowPtr[idx] * (1.0 / 12.0), 0.0, 1.0);
                    const double oceanAlbedo = std::fma(seaIceFrac, AlbedoSeaIce - AlbedoOcean, AlbedoOcean);
                    const double landAlbedo = std::fma(snowFrac, AlbedoSnow - AlbedoLand, AlbedoLand);
                    const double clampedLand = std::clamp(landShare, 0.0, 1.0);
                    const double albedo = std::fma(clampedLand, landAlbedo - oceanAlbedo, oceanAlbedo);
                    const double alphaClearLocal = 0.045 + 0.88 * albedo, alphaCloudLocal = 0.32 + 0.48 * albedo;
                    const double oneMinusLocalBond = 1.0 - std::fma(std::clamp(cloudPtr[idx], 0.0, 1.0), alphaCloudLocal - alphaClearLocal, alphaClearLocal);
                    double absorbed = toaFlux * cosZ * oneMinusLocalBond;
                    double qRedist = qRedistBase * oneMinusLocalBond;
                    if constexpr (Aerosol) {
                        const double volcTau = volcPtr ? volcPtr[idx] : 0.0;
                        const double vTrans = volcTau > 0.0 && cosZ > 0.0 ? core::approx::exp(-volcTau / std::max(0.15, cosZ)) : 1.0;
                        const double vRedist = volcTau > 0.0 ? core::approx::exp(-volcTau * 2.0) : 1.0;
                        const double excessDust = dustTransPtr ? std::max(0.0, dustTransPtr[idx] - 2.0e-6) : 0.0;
                        const double dTrans = excessDust > 0.0 ? core::approx::exp(-0.55 * std::min(6.0, excessDust * 4.0e4)) : 1.0;
                        absorbed = absorbed * vTrans * dTrans;
                        qRedist = qRedist * vRedist * dTrans;
                    }
                    const double qLocal = std::fma(meridionalShare, qRedist - absorbed, absorbed) + qGeo;
                    double radEq = std::sqrt(std::sqrt(std::max(1.0, qLocal * invEpsSigma))) - WeatherLapseRate * oroHere;
                    const double magmaHere = magmaPtr ? std::clamp(magmaPtr[idx], 0.0, 1.0) : 0.0;
                    if (magmaHere > 0.01) radEq = std::fma(magmaHere, std::max(radEq, lavaTargetCap) - radEq, radEq);
                    const double oceanW = sstPtr ? std::clamp(1.0 - landMaskHere, 0.0, 1.0) : 0.0;
                    const double eqTemp = oceanW > 0.0 ? std::fma(0.65 * oceanW, sstPtr[idx] - radEq, radEq) : radEq;
                    const double tRef = std::max(180.0, tempPtr[idx]);
                    const double atmRadTau = std::clamp(atmRadTauNum / (tRef * tRef * tRef), 1.5 * 86400.0, 400.0 * 86400.0);
                    const double oceanTau = std::max(atmRadTau, 25.0 * 86400.0);
                    const double thermalTau = std::fma(clampedLand, atmRadTau - oceanTau, oceanTau);
                    const double tAdv = rowSeaTempAdv[i] - WeatherLapseRate * oroHere;
                    const double tNow = tAdv + (eqTemp - tAdv) * -core::approx::expm1(-dt / thermalTau);
                    nextTempPtr[idx] = tNow;

                    const double frontStrength = std::clamp((gradTMag - 28.0) * (1.0 / 36.0), 0.0, 1.0);
                    const double cycLift = std::clamp((coriolisSign * (zeta - rowZonalVort)) * (1.0 / 1.5e-5), -1.15, 1.15);
                    const double tAnom = (tNow + WeatherLapseRate * oroHere) - rowZonalT;
                    const double thermalLift = std::clamp(tAnom * 0.0625, -0.5, 0.5) * (0.4 + 0.6 * landShare);
                    const double hadleySub = hadleySubBase * std::clamp(0.75 - 0.50 * cycLift - 0.35 * thermalLift, 0.0, 1.0);
                    const double itczLift = itczLiftBase * std::clamp(0.55 + 0.45 * thermalLift, 0.0, 1.0);
                    const double oroLift = std::clamp((oroHere - oroDep) * (1.0 / 850.0), -1.0, 1.0);
                    vertMotionPtr[idx] = std::clamp(
                        0.96 * cycLift + 0.48 * frontStrength + 0.26 * itczLift - 0.24 * hadleySub
                        + 0.65 * oroLift + 0.32 * thermalLift + (magmaHere > 0.01 ? 0.85 * magmaHere : 0.0), -1.2, 1.4);

                    const double pEddyGeo = rhoAir * f * (streamPtr[idx] - rowZonalPsi) * 0.18;
                    pressPtr[idx] = pressureScale * std::clamp(
                        StandardPressurePa + pEddyGeo - 860.0 * cycLift - 85.0 * tAnom + 220.0 * hadleySub - 200.0 * itczLift,
                        96500.0, 104200.0);
                }
            };
            if (hasAerosol) runLocalRow(std::true_type{});
            else runLocalRow(std::false_type{});
        }
    };
    if (workers && nLat >= 16) workers->parallelFor(nLat, evalAdvectRows, 4);
    else evalAdvectRows(0, nLat);
}

} // namespace derivean::weather
