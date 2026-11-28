// Cohesive pure spectral Y_lm atmosphere integrator and spherical field sampler (~322 lines).
#include "sphere/fn/SpectralAir.hpp"

#include "astronomy/fn/DeepTime.hpp"
#include "astronomy/fn/Sky.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SpectralBasis.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double Gravity = 9.81;           // m/s²
constexpr double ScaleHeight = 8400.0;     // m, atmospheric scale height
constexpr double LapseRate = 0.0065;       // K/m, tropospheric lapse rate
constexpr double SeaPressure = 101325.0;   // Pa
constexpr double AirDensity = 1.225;       // kg/m³
constexpr double SolarConstant = 1361.0;   // W/m² at 1 AU (scaled by deep-time luminosity)
constexpr double AlbedoOcean = 0.08;
constexpr double AlbedoLand = 0.25;
constexpr double HyperViscosity = 2.0e15;  // m⁴/s biharmonic damping (analytic exp(-ν k⁴ dt))

// Clausius-Clapeyron column moisture capacity (kg/m²) at surface temperature T (K).
double vapourCapacity(double kelvin) {
    const double c = std::clamp(kelvin - 273.15, -50.0, 45.0);
    return 4.5 * std::exp(17.67 * c / (c + 243.5));
}

// Smooth bilinear sample on the Gauss-Legendre (lat, lon) grid (periodic in lon, clamped at poles).
double sampleGrid(const SpectralBasis& b, const std::vector<double>& field, double latRad, double lonRad) {
    const int nLat = b.nLat, nLon = b.nLon;
    double uLon = std::fmod(lonRad, 2.0 * std::numbers::pi);
    if (uLon < 0) uLon += 2.0 * std::numbers::pi;
    const double fi = uLon * double(nLon) / (2.0 * std::numbers::pi);
    const int i0 = int(std::floor(fi)) % nLon;
    const int i1 = (i0 + 1) % nLon;
    const double tx = fi - std::floor(fi);

    // b.lat is descending from north (+π/2) to south (-π/2).
    int j0 = 0, j1 = 0;
    double ty = 0.0;
    if (latRad >= b.lat.front()) {
        j0 = j1 = 0;
    } else if (latRad <= b.lat.back()) {
        j0 = j1 = nLat - 1;
    } else {
        // Binary search descending b.lat.
        int lo = 0, hi = nLat - 1;
        while (hi - lo > 1) {
            const int mid = (lo + hi) >> 1;
            if (b.lat[size_t(mid)] >= latRad) lo = mid;
            else hi = mid;
        }
        j0 = lo, j1 = hi;
        ty = (b.lat[size_t(j0)] - latRad) / std::max(1e-12, b.lat[size_t(j0)] - b.lat[size_t(j1)]);
    }
    const double r0 = field[size_t(j0) * size_t(nLon) + size_t(i0)] * (1.0 - tx) + field[size_t(j0) * size_t(nLon) + size_t(i1)] * tx;
    const double r1 = field[size_t(j1) * size_t(nLon) + size_t(i0)] * (1.0 - tx) + field[size_t(j1) * size_t(nLon) + size_t(i1)] * tx;
    return r0 * (1.0 - ty) + r1 * ty;
}

// Semi-Lagrangian departure point on S² along (-u, -v) * dt (exact 3D rotation, no polar singularity!).
void departureLatLon(double lat, double lon, double u, double v, double dt, double& outLat, double& outLon) {
    const double cosL = std::cos(lat), sinL = std::sin(lat);
    const double cosO = std::cos(lon), sinO = std::sin(lon);
    const Vec3 p{cosL * cosO, cosL * sinO, sinL};
    const Vec3 east{-sinO, cosO, 0.0};
    const Vec3 north{-sinL * cosO, -sinL * sinO, cosL};
    const Vec3 disp = (east * (-u * dt) + north * (-v * dt)) * (1.0 / PlanetRadius);
    const Vec3 dep = normalized(p + disp);
    outLat = std::asin(std::clamp(dep.z, -1.0, 1.0));
    outLon = std::atan2(dep.y, dep.x);
}

} // namespace

SpectralAir makeSpectralAir(const SpherePlanet& planet, int truncation) {
    SpectralAir air;
    air.basis = makeSpectralBasis(truncation);
    air.rotation = 2.0 * std::numbers::pi / deepTimeAt(planet.time).siderealDay;

    const SpectralBasis& b = air.basis;
    const size_t total = size_t(b.nLat) * size_t(b.nLon);
    air.orography.assign(total, 0.0);
    air.landMask.assign(total, 0.0);
    air.magma.assign(total, 0.0);
    air.vorticity.assign(total, 0.0);
    air.stream.assign(total, 0.0);
    air.eastWind.assign(total, 0.0);
    air.northWind.assign(total, 0.0);
    air.temperature.assign(total, 288.0);
    air.moisture.assign(total, 15.0);
    air.pressure.assign(total, SeaPressure);
    air.precipitation.assign(total, 0.0);
    air.cloudCover.assign(total, 0.3);
    air.dust.assign(total, 1e-8);

    const IcoGrid& grid = *planet.grid;
    const double baseElev = planet.surfaceWater > 0.0 ? planet.seaLevel : -4000.0;
    const double magmaExcess = std::max(0.0, planet.surfaceKelvin - 290.0);
    int32_t hint = 0;
    for (int j = 0; j < b.nLat; ++j) {
        const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
        for (int i = 0; i < b.nLon; ++i) {
            const double lon = 2.0 * std::numbers::pi * double(i) / double(b.nLon);
            const Vec3 dir{cosL * std::cos(lon), cosL * std::sin(lon), sinL};
            const TriangleSample s = locateTriangle(grid, dir, hint);
            hint = s.v[0];
            const size_t idx = size_t(j) * size_t(b.nLon) + size_t(i);
            const double elev = sampleField(planet.elevation, s);
            const double above = std::max(0.0, elev - baseElev);
            const double magma = std::clamp(sampleField(planet.magmaShare, s), 0.0, 1.0);
            air.orography[idx] = above;
            air.landMask[idx] = (planet.surfaceWater > 0.0 && elev <= planet.seaLevel) ? 0.0 : 1.0;
            air.magma[idx] = magma;
            const double t = std::clamp(250.0 + 52.0 * cosL - LapseRate * above, 220.0, 315.0) + magma * magmaExcess;
            air.temperature[idx] = t;
            air.moisture[idx] = (air.landMask[idx] > 0.5 ? 0.55 : 0.78) * vapourCapacity(t);

            // Seed realistic mid-latitude westerly jets (u > 0 around |sinL| = 0.65) + Rossby waves.
            // Since ζ = -(1/R) d(u cos φ)/dμ, a westerly jet requires ζ > 0 poleward and ζ < 0 equatorward in NH (opposite in SH).
            const double jetSign = sinL >= 0 ? 1.0 : -1.0;
            const double midLat = std::exp(-std::pow((std::abs(sinL) - 0.65) / 0.18, 2.0));
            const double wave = 0.15 * std::sin(5.0 * lon + 1.3 * sinL) + 0.1 * std::cos(4.0 * lon - 2.0 * sinL);
            air.vorticity[idx] = jetSign * 2.6e-5 * ((std::abs(sinL) - 0.65) / 0.18) * midLat + 6.0e-6 * wave * midLat;
        }
    }

    toSpectral(b, air.vorticity, air.zetaRe, air.zetaIm);
    std::vector<double> psiRe(static_cast<size_t>(b.modes)), psiIm(static_cast<size_t>(b.modes));
    for (int k = 0; k < b.modes; ++k) {
        psiRe[size_t(k)] = air.zetaRe[size_t(k)] * b.lapInv[size_t(k)];
        psiIm[size_t(k)] = air.zetaIm[size_t(k)] * b.lapInv[size_t(k)];
    }
    toGrid(b, psiRe, psiIm, air.stream);
    windFromStream(b, psiRe, psiIm, air.eastWind, air.northWind);
    return air;
}

void syncSpectralAirSurface(SpectralAir& air, const SpherePlanet& planet) {
    const SpectralBasis& b = air.basis;
    const IcoGrid& grid = *planet.grid;
    air.rotation = planet.mantle.omega;
    const double baseElev = planet.surfaceWater > 0.0 ? planet.seaLevel : -4000.0;
    int32_t hint = -1;
    for (int j = 0; j < b.nLat; ++j) {
        const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
        for (int i = 0; i < b.nLon; ++i) {
            const double lon = 2.0 * std::numbers::pi * double(i) / double(b.nLon);
            const Vec3 u{cosL * std::cos(lon), cosL * std::sin(lon), sinL};
            const TriangleSample s = locateTriangle(grid, u, hint);
            hint = s.v[0];
            const size_t idx = size_t(j) * size_t(b.nLon) + size_t(i);
            const double elev = sampleField(planet.elevation, s);
            air.orography[idx] = std::max(0.0, elev - baseElev);
            air.landMask[idx] = (planet.surfaceWater > 0.0 && elev <= planet.seaLevel) ? 0.0 : 1.0;
            air.magma[idx] = std::clamp(sampleField(planet.magmaShare, s), 0.0, 1.0);
        }
    }
}

void stepSpectralAir(SpectralAir& air, const SpherePlanet& planet, const Instant& instant, double dt) {
    const SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);

    // 1. Exact spectral Poisson inversion: ψ_lm = -R² / (l(l+1)) · ζ_lm (0 CG iterations!).
    std::vector<double> psiRe(static_cast<size_t>(b.modes)), psiIm(static_cast<size_t>(b.modes));
    for (int k = 0; k < b.modes; ++k) {
        psiRe[size_t(k)] = air.zetaRe[size_t(k)] * b.lapInv[size_t(k)];
        psiIm[size_t(k)] = air.zetaIm[size_t(k)] * b.lapInv[size_t(k)];
    }
    toGrid(b, psiRe, psiIm, air.stream);
    windFromStream(b, psiRe, psiIm, air.eastWind, air.northWind);

    // 2. Real S2 solar geometry at `instant`.
    const Sky sky = skyAt(instant);
    const Vec3 sunDir = normalized(sky.sun);
    const double sunDistAU = length(sky.sun) / 1.495978707e11;
    const double toaFlux = SolarConstant * sky.deep.luminosity / std::max(0.5, sunDistAU * sunDistAU);

    // 3. Semi-Lagrangian advection on S² + physical forcing (insolation, baroclinic jets, moisture, dust).
    std::vector<double> absVort(total);
    for (int j = 0; j < nLat; ++j) {
        const double f = 2.0 * air.rotation * b.mu[size_t(j)];
        for (int i = 0; i < nLon; ++i) {
            const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
            // Potential vorticity proxy: ζ + f + f * h / H_scale (orographic Rossby forcing).
            absVort[idx] = air.vorticity[idx] + f * (1.0 + air.orography[idx] / (2.0 * ScaleHeight));
        }
    }

    std::vector<double> nextVort(total), nextTemp(total), nextMoist(total), nextDust(total);
    const double frictionRate = 1.0 / (7.0 * 86400.0);
    const double jetRelaxRate = 1.0 / (12.0 * 86400.0);
    const double magmaExcess = std::max(0.0, planet.surfaceKelvin - 290.0);

    for (int j = 0; j < nLat; ++j) {
        const double lat = b.lat[size_t(j)], sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
        const double f = 2.0 * air.rotation * sinL;
        for (int i = 0; i < nLon; ++i) {
            const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
            const double lon = 2.0 * std::numbers::pi * double(i) / double(nLon);
            double dLat = lat, dLon = lon;
            departureLatLon(lat, lon, air.eastWind[idx], air.northWind[idx], dt, dLat, dLon);

            // Advected vorticity + thermal jet forcing + surface drag.
            const double qDep = sampleGrid(b, absVort, dLat, dLon);
            double zeta = qDep - f * (1.0 + air.orography[idx] / (2.0 * ScaleHeight));
            const double jetSign = sinL >= 0 ? 1.0 : -1.0;
            const double jetTarget = jetSign * 2.8e-5 * ((std::abs(sinL) - 0.65) / 0.2) * std::exp(-std::pow((std::abs(sinL) - 0.65) / 0.2, 2.0));
            const double drag = frictionRate * (1.0 + 1.5 * air.landMask[idx] + air.orography[idx] / 1500.0);
            zeta += dt * (jetRelaxRate * (jetTarget - zeta) - drag * zeta);
            nextVort[idx] = zeta;

            // Radiative equilibrium temperature from real S2 Sun direction!
            const Vec3 dir{cosL * std::cos(lon), cosL * std::sin(lon), sinL};
            const double cosZ = std::max(0.0, dot(dir, sunDir));
            const double albedo = air.landMask[idx] > 0.5 ? AlbedoLand : AlbedoOcean;
            const double absorbed = toaFlux * cosZ * (1.0 - albedo) * (1.0 - 0.35 * air.cloudCover[idx]);
            // Greenhouse-adjusted radiative equilibrium (T_eq ~ 288 K global mean) + Hadean magma ocean heating.
            const double eqTemp = std::clamp(236.0 + 0.115 * absorbed + 22.0 * cosL - LapseRate * air.orography[idx], 210.0, 325.0)
                                + air.magma[idx] * magmaExcess;
            const double thermalTau = air.landMask[idx] > 0.5 ? 2.5 * 86400.0 : 25.0 * 86400.0;
            const double tAdv = sampleGrid(b, air.temperature, dLat, dLon);
            const double tNow = tAdv + (eqTemp - tAdv) * (1.0 - std::exp(-dt / thermalTau));
            nextTemp[idx] = tNow;

            // Moisture: ocean evaporation + advection + Clausius-Clapeyron condensation → rain & clouds.
            const double cap = vapourCapacity(tNow);
            double m = sampleGrid(b, air.moisture, dLat, dLon);
            const double speed = std::hypot(air.eastWind[idx], air.northWind[idx]);
            if (air.landMask[idx] < 0.5 && planet.surfaceWater > 0) {
                const double evap = 1.4e-6 * (speed + 3.0) * std::max(0.0, cap - m) * dt;
                m += evap;
            }
            const double onset = 0.82 * cap;
            double rain = 0.0;
            if (m > onset) {
                const double condensed = (m - onset) * (1.0 - std::exp(-dt / 10800.0));
                m -= condensed;
                rain = condensed / (1000.0 * dt);   // kg/m²/s → m/s water depth
            }
            nextMoist[idx] = std::max(0.0, m);
            air.precipitation[idx] = rain;
            const double rh = std::clamp(m / std::max(0.1, cap), 0.0, 1.0);
            air.cloudCover[idx] = std::clamp((rh - 0.45) / 0.48, 0.0, 1.0);

            // Surface pressure from geostrophic streamfunction + thermal anomaly.
            air.pressure[idx] = std::clamp(SeaPressure + AirDensity * f * air.stream[idx] * 0.25 - 45.0 * (tNow - 288.0), 92000.0, 105500.0);

            // Dust / sea-salt aerosol transport & source/washout.
            double d = sampleGrid(b, air.dust, dLat, dLon);
            const double arid = air.landMask[idx] * std::max(0.0, 1.0 - rh * 1.4);
            if (arid > 0.1 && speed > 6.0) d += 1.5e-12 * arid * (speed - 6.0) * (speed - 6.0) * dt;
            d *= std::exp(-dt * (1.0 / (4.0 * 86400.0) + 600.0 * rain));
            nextDust[idx] = std::max(1e-9, d);
        }
    }

    // 4. Transform vorticity back to spectral space & apply exact analytic hyperdamping exp(-ν k⁴ dt).
    toSpectral(b, nextVort, air.zetaRe, air.zetaIm);
    air.zetaRe[0] = 0.0;
    air.zetaIm[0] = 0.0;
    for (int k = 1; k < b.modes; ++k) {
        const double damp = std::exp(-HyperViscosity * b.lapSq[size_t(k)] * dt);
        air.zetaRe[size_t(k)] *= damp;
        air.zetaIm[size_t(k)] *= damp;
    }
    toGrid(b, air.zetaRe, air.zetaIm, air.vorticity);
    // Refresh streamfunction and winds from the newly damped vorticity so queries never lag one step.
    for (int k = 0; k < b.modes; ++k) {
        psiRe[size_t(k)] = air.zetaRe[size_t(k)] * b.lapInv[size_t(k)];
        psiIm[size_t(k)] = air.zetaIm[size_t(k)] * b.lapInv[size_t(k)];
    }
    toGrid(b, psiRe, psiIm, air.stream);
    windFromStream(b, psiRe, psiIm, air.eastWind, air.northWind);
    air.temperature.swap(nextTemp);
    air.moisture.swap(nextMoist);
    air.dust.swap(nextDust);
    air.timeSeconds += dt;
}

AirSample sampleSpectralAir(const SpectralAir& air, Vec3 unitDir, double altitude) {
    const Vec3 u = normalized(unitDir);
    const double lat = std::asin(std::clamp(u.z, -1.0, 1.0));
    const double lon = std::atan2(u.y, u.x);
    const SpectralBasis& b = air.basis;

    const double uEast = sampleGrid(b, air.eastWind, lat, lon);
    const double vNorth = sampleGrid(b, air.northWind, lat, lon);
    const SurfaceFrame frame = geographicFrame(u);
    const double heightFactor = std::clamp(0.65 + 0.35 * (altitude / 2000.0), 0.5, 2.2);

    const double surfT = sampleGrid(b, air.temperature, lat, lon);
    const double surfOro = sampleGrid(b, air.orography, lat, lon);
    const double temp = std::max(185.0, surfT - LapseRate * std::max(0.0, altitude - surfOro));
    const double surfP = sampleGrid(b, air.pressure, lat, lon);
    const double pressure = surfP * std::exp(-altitude / ScaleHeight);
    const double moist = sampleGrid(b, air.moisture, lat, lon);
    const double rh = std::clamp(moist / std::max(0.1, vapourCapacity(surfT)), 0.0, 1.0);
    const double precip = sampleGrid(b, air.precipitation, lat, lon);
    const double snowShare = std::clamp((275.15 - temp) / 4.0, 0.0, 1.0);

    AirSample out;
    out.wind = (frame.first * uEast + frame.second * vNorth) * heightFactor;
    out.temperature = temp;
    out.pressure = pressure;
    out.humidity = rh;
    out.precipitation = precip;
    out.snowShare = snowShare;
    out.cloudCover = sampleGrid(b, air.cloudCover, lat, lon);
    out.dust = sampleGrid(b, air.dust, lat, lon) * std::exp(-std::max(0.0, altitude) / 3000.0);
    return out;
}

} // namespace derivean::sim
