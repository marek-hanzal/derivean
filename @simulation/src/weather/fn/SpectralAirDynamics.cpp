#include "weather/fn/SpectralAir.hpp"
#include "weather/fn/SpectralAirInternal.hpp"

#include "astronomy/fn/Place.hpp"
#include "astronomy/fn/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "physics/constant/Water.hpp"
#include "spectral/fn/SpectralBasis.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/StormSystems.hpp"
#include "weather/fn/WeatherTransport.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::weather {
namespace {

// Truncation-independent biharmonic damping time at the shortest resolved wave (~8 hours).
constexpr double ShortestWaveDampSec = 8.0 * 3600.0;

} // namespace

void stepSpectralAir(SpectralAir& air, const SpectralAirContext& ctx, const astronomy::Instant& instant, double dt, core::Workers* workers) {
    const spectral::SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);

    static thread_local AirStepWorkspace tlsAirWs;
    auto& aws = tlsAirWs;

    // 0. Sync live magmatic water emissions (decreased rock/interior stock) directly into
    //    uncondensed atmospheric vapour so SpectralAir never lags Planet until the next geo commit.
    const double targetInteriorKg = (ctx.rockWaterM3 + ctx.iceSheetWaterM3) * physics::LiquidEquivalentDensity;
    if (air.waterLedger.initialMassKg > 0.0 && targetInteriorKg >= 0.0
        && targetInteriorKg < air.waterLedger.interiorMassKg) {
        const double emittedKg = air.waterLedger.interiorMassKg - targetInteriorKg;
        air.waterLedger.interiorMassKg = targetInteriorKg;
        air.waterLedger.uncondensedMassKg += emittedKg;
    }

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
    const double toaFlux = astronomy::irradiance(sky);

    // 3. Zonal means + locally conservative vapour transport + semi-Lagrangian dynamics & hydrology.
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

    advectSpectralAirRows(air, ctx, aws, sunDir, toaFlux, dt, workers);
    stepSpectralAirMoisture(air, ctx, aws, dt, workers);

    // 4. Transform vorticity back to spectral space & apply exact analytic Rossby-Haurwitz rotation exp(+i ω_R dt)
    //    together with exact analytic hyperdamping exp(-ν k⁴ dt) (unitary & unconditionally stable for all dt!).
    spectral::toSpectral(b, aws.nextVort, air.zetaRe, air.zetaIm, &aws.ws);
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
    stepStormSystems(air, ctx, dt, instant.seconds + dt);
    air.timeSeconds += dt;
}

} // namespace derivean::weather
