// Cohesive pure spectral Y_lm atmosphere integrator, unitary Rossby propagator, closed water cycle & weather packer (~698 lines).
#include "sphere/fn/SpectralAir.hpp"

#include "astronomy/fn/DeepTime.hpp"
#include "astronomy/fn/Place.hpp"
#include "astronomy/fn/Sky.hpp"
#include "core/fn/Noise.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SpectralBasis.hpp"
#include "sphere/fn/StormSystems.hpp"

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
constexpr double AlbedoOcean = 0.08;
constexpr double AlbedoLand = 0.25;
constexpr double HyperViscosity = 6.0e15;  // m⁴/s biharmonic damping (analytic exp(-ν k⁴ dt))
constexpr double WaterDensity = 1000.0;    // kg/m³ freshwater-equivalent stock

void reserveLakes(WaterCycleLedger& ledger, double volume) {
    const double delta = std::min(ledger.oceanMassKg, volume * WaterDensity - ledger.lakeMassKg);
    ledger.lakeMassKg += delta;
    ledger.oceanMassKg -= delta;
}

// Clausius-Clapeyron column moisture capacity (kg/m²) at surface temperature T (K).
double vapourCapacity(double kelvin) {
    const double c = std::clamp(kelvin - 273.15, -50.0, 45.0);
    return 4.5 * std::exp(17.67 * c / (c + 243.5));
}

// Authoritative connected wet-ocean share [0, 1] at triangle sample `s` (excludes dry endorheic basins and
// visual 1-ring shoreline dilation; DREV-015).
double sampleWetOceanShare(const SpherePlanet& planet, const TriangleSample& s, double elev) {
    if (planet.surfaceWater <= 0.0) return 0.0;
    if (planet.oceanWet.size() == planet.elevation.size()) {
        const double w = double(planet.oceanWet[size_t(s.v[0])]) * s.w[0]
                       + double(planet.oceanWet[size_t(s.v[1])]) * s.w[1]
                       + double(planet.oceanWet[size_t(s.v[2])]) * s.w[2];
        return std::clamp(w, 0.0, 1.0);
    }
    return elev <= planet.seaLevel ? 1.0 : 0.0;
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
    air.snowpack.assign(total, 0.0);
    air.soilMoisture.assign(total, 0.0);
    air.surfaceWater.assign(total, 0.0);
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
            air.landMask[idx] = 1.0 - sampleWetOceanShare(planet, s, elev);
            air.magma[idx] = magma;
            const double t = std::clamp(250.0 + 52.0 * cosL - LapseRate * above, 220.0, 315.0) + magma * magmaExcess;
            air.temperature[idx] = t;

            // Break zonal symmetry with organic 3D spherical Rossby cyclones/anticyclones at baroclinic scale (l ~ 6..12).
            const uint64_t seed = planet.seed;
            const double eddyA = gradientNoise3(seed ^ 0x524F5353ULL, dir.x * 5.2, dir.y * 5.2, dir.z * 5.2);
            const double eddyB = gradientNoise3(seed ^ 0x524F5354ULL, dir.x * 9.5, dir.y * 9.5, dir.z * 9.5);
            const double eddyC = gradientNoise3(seed ^ 0x524F5355ULL, dir.x * 15.0, dir.y * 15.0, dir.z * 15.0);
            const double eddyMix = 0.55 * eddyA + 0.30 * eddyB + 0.15 * eddyC;

            // Patchy 3D convective clusters & oceanic subtropical gyres (NEVER uniform horizontal latitude bands!).
            const double latShift = 0.24 * eddyA;
            const double gyrePatch = std::clamp(0.5 - 1.1 * eddyB, 0.0, 1.0);
            const double subtropDry = std::exp(-std::pow((std::abs(sinL + latShift) - 0.44) / 0.22, 2.0)) * gyrePatch * (0.45 + 0.55 * (1.0 - 0.5 * air.landMask[idx]));
            const double mjoPatch = std::pow(std::clamp(eddyB + 0.45, 0.0, 1.0), 1.8);
            const double itczMoist = std::exp(-std::pow((sinL + latShift) / 0.22, 2.0)) * mjoPatch;
            const double baseRh = (air.landMask[idx] > 0.5 ? 0.44 : 0.62) - 0.14 * subtropDry + 0.12 * itczMoist + 0.26 * eddyMix;
            air.moisture[idx] = std::clamp(baseRh, 0.16, 0.88) * vapourCapacity(t);
            if (planet.surfaceWater > 0.0 && air.landMask[idx] > 0.0) {
                const double land = air.landMask[idx];
                air.snowpack[idx] = t < 272.0 ? land * std::clamp((272.0 - t) * 4.0, 0.0, 80.0) : 0.0;
                air.soilMoisture[idx] = land * std::clamp(baseRh * 90.0, 8.0, 120.0);
            }
            air.cloudCover[idx] = std::clamp(0.32 + 0.48 * eddyMix + 0.22 * itczMoist - 0.20 * subtropDry, 0.0, 1.0);

            // Seed lively mid-latitude westerly jets + closed-core Rossby cyclones & anticyclones (peak ~18-26 m/s).
            // Smooth Coriolis sign `tanh(sinL / 0.18)` vanishes cleanly at the equator (zero ±1 equatorial seam!).
            const double coriolisSign = std::tanh(sinL / 0.18);
            const double midLat = std::exp(-std::pow((std::abs(sinL) - 0.62) / 0.24, 2.0));
            const double eddyEnvelope = 0.28 + 0.72 * std::exp(-std::pow((std::abs(sinL) - 0.55) / 0.34, 2.0));
            air.vorticity[idx] = coriolisSign * 2.8e-5 * ((std::abs(sinL) - 0.62) / 0.22) * midLat
                               + 2.8e-5 * eddyMix * eddyEnvelope;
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
    initStormSystems(air, planet);

    // Initialize closed global hydrologic mass ledger across ocean, vapour, snowpack, surface water & soil (DREV-014).
    const double areaScale = (2.0 * std::numbers::pi * PlanetRadius * PlanetRadius) / double(b.nLon);
    WaterCycleLedger ledger{};
    air.condensedReferenceKg = std::max(0.0, planet.surfaceWater) * WaterDensity;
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
    const double available = std::max(0.0, planet.ledger.waterInventory) * WaterDensity;
    const double seeded = ledger.totalMassKg();
    const double uncondensed = std::max(0.0, available - air.condensedReferenceKg);
    ledger.uncondensedMassKg = std::max(0.0, uncondensed - seeded);
    ledger.oceanMassKg = std::max(0.0, air.condensedReferenceKg - std::max(0.0, seeded - uncondensed));
    reserveLakes(ledger, planet.freshwaterVolume);
    ledger.initialMassKg = ledger.totalMassKg();
    air.waterLedger = ledger;
    return air;
}

void syncSpectralAirSurface(SpectralAir& air, const SpherePlanet& planet) {
    // Add only newly condensed water. Rebinding the absolute ocean mass would overwrite weather's
    // evaporation and precipitation, and calling synchronization twice would change the budget.
    const double target = std::max(0.0, planet.surfaceWater) * WaterDensity;
    const double condensed = std::min(air.waterLedger.uncondensedMassKg, std::max(0.0, target - air.condensedReferenceKg));
    air.waterLedger.uncondensedMassKg -= condensed;
    air.waterLedger.oceanMassKg += condensed;
    air.condensedReferenceKg = target;
    reserveLakes(air.waterLedger, planet.freshwaterVolume);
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
            air.landMask[idx] = 1.0 - sampleWetOceanShare(planet, s, elev);
            air.magma[idx] = std::clamp(sampleField(planet.magmaShare, s), 0.0, 1.0);
        }
    }
}

void stepSpectralAir(SpectralAir& air, const SpherePlanet& planet, const Instant& instant, double dt) {
    const SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);

    // 1. Reuse streamfunction & winds already synced by makeSpectralAir / end of prior step (DREV-026).
    std::vector<double> psiRe(static_cast<size_t>(b.modes)), psiIm(static_cast<size_t>(b.modes));
    if (air.stream.size() != total || air.eastWind.size() != total || air.northWind.size() != total) {
        for (int k = 0; k < b.modes; ++k) {
            psiRe[size_t(k)] = air.zetaRe[size_t(k)] * b.lapInv[size_t(k)];
            psiIm[size_t(k)] = air.zetaIm[size_t(k)] * b.lapInv[size_t(k)];
        }
        toGrid(b, psiRe, psiIm, air.stream);
        windFromStream(b, psiRe, psiIm, air.eastWind, air.northWind);
    }

    // 2. Real S2 solar geometry & TOA irradiance (W/m², L / 4πr²) at `instant`.
    const Sky sky = skyAt(instant);
    const Vec3 sunDir = sunDirection(sky);
    const double toaFlux = irradiance(sky);

    // 3. Semi-Lagrangian advection on S² + exact analytic β-effect, baroclinic eddies, fronts & moisture.
    std::vector<double> seaTemp(total);
    std::vector<double> zonalSeaTemp(size_t(nLat), 288.0);
    std::vector<double> zonalStream(size_t(nLat), 0.0);
    std::vector<double> zonalVort(size_t(nLat), 0.0);
    for (int j = 0; j < nLat; ++j) {
        double sumT = 0.0, sumPsi = 0.0, sumZ = 0.0;
        for (int i = 0; i < nLon; ++i) {
            const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
            // Sea-level reduced potential temperature so mountain lapse cooling never fakes +17 hPa sea-level highs!
            const double tSea = air.temperature[idx] + LapseRate * air.orography[idx];
            seaTemp[idx] = tSea;
            sumT += tSea;
            sumPsi += air.stream[idx];
            sumZ += air.vorticity[idx];
        }
        zonalSeaTemp[size_t(j)] = sumT / double(nLon);
        zonalStream[size_t(j)] = sumPsi / double(nLon);
        zonalVort[size_t(j)] = sumZ / double(nLon);
    }

    std::vector<double> nextVort(total), nextTemp(total), nextMoist(total), nextCloud(total), nextDust(total);
    std::vector<double> advMoist(total), vertMotionGrid(total);
    if (air.snowpack.size() != total) air.snowpack.assign(total, 0.0);
    if (air.soilMoisture.size() != total) air.soilMoisture.assign(total, 0.0);
    if (air.surfaceWater.size() != total) air.surfaceWater.assign(total, 0.0);
    const double areaScale = (2.0 * std::numbers::pi * PlanetRadius * PlanetRadius) / double(nLon);
    double preAdvVapourKg = 0.0;
    for (int j = 0; j < nLat; ++j) {
        const double cellArea = b.weight[size_t(j)] * areaScale;
        for (int i = 0; i < nLon; ++i) preAdvVapourKg += air.moisture[size_t(j) * size_t(nLon) + size_t(i)] * cellArea;
    }
    // Physical Earth Ekman spindown (~3.0 days) balanced against jet & baroclinic eddy forcing keeps synoptic winds
    // permanently in Earth's 8-26 m/s regime across months/years with zero super-rotation runaway!
    const double frictionRate = 1.0 / (3.0 * 86400.0);
    const double jetRelaxRate = 1.0 / (3.2 * 86400.0);
    const double eddyForceRate = 1.0 / (2.2 * 86400.0);
    const double magmaExcess = std::max(0.0, planet.surfaceKelvin - 290.0);
    const double driftPhase = air.timeSeconds * 1.4e-6;
    const uint64_t seed = planet.seed;

    for (int j = 0; j < nLat; ++j) {
        const double lat = b.lat[size_t(j)], sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
        const double f = 2.0 * air.rotation * sinL;
        const double coriolisSign = std::tanh(sinL / 0.18); // strictly smooth through 0 at equator!
        const int jm = std::max(0, j - 1);
        const int jp = std::min(nLat - 1, j + 1);
        const double dLatSpan = std::max(1e-3, std::abs(b.lat[size_t(jm)] - b.lat[size_t(jp)]));
        for (int i = 0; i < nLon; ++i) {
            const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
            const double lon = 2.0 * std::numbers::pi * double(i) / double(nLon);
            const Vec3 dir{cosL * std::cos(lon), cosL * std::sin(lon), sinL};
            double dLat = lat, dLon = lon;
            departureLatLon(lat, lon, air.eastWind[idx], air.northWind[idx], dt, dLat, dLon);

            // Semi-Lagrangian relative vorticity advection + stratified orographic PV.
            // Planetary Rossby-Haurwitz beta propagation (-β v) is integrated analytically in spectral space (Step 4)
            // as an exact unitary phase rotation exp(+i 2Ωm/(l(l+1)) dt) — unconditionally stable for all dt and all t!
            const double oroDep = sampleGrid(b, air.orography, dLat, dLon);
            const double oroPv = std::clamp(f * (oroDep - air.orography[idx]) / (6.0 * ScaleHeight), -5.0e-6, 5.0e-6);
            double zeta = sampleGrid(b, air.vorticity, dLat, dLon) + oroPv;
            // Wavy Rossby-meandered jet stream + strong closed-core 3D cyclones & anticyclones (prevents horizontal smearing!).
            const double cosP = std::cos(driftPhase), sinP = std::sin(driftPhase);
            const Vec3 rDir{dir.x * cosP + dir.y * sinP, -dir.x * sinP + dir.y * cosP, dir.z};
            const double jetWave = 0.16 * std::sin(3.0 * lon - driftPhase * 1.4) + 0.10 * std::cos(4.0 * lon + driftPhase * 0.9);
            const double absJetLat = std::abs(sinL + jetWave);
            const double midBand = std::exp(-std::pow((absJetLat - 0.60) / 0.24, 2.0));
            const double jetTarget = coriolisSign * 2.2e-5 * ((absJetLat - 0.60) / 0.22) * midBand;

            // Drifting 3D baroclinic eddy forcing at cyclone scale (l ~ 5..10) drives strong meridional N-S flow & closed cells!
            const double baroEddy =
                0.62 * gradientNoise3(seed ^ 0x4241524FULL, rDir.x * 4.8, rDir.y * 4.8, rDir.z * 4.8 + driftPhase * 0.25)
              + 0.38 * gradientNoise3(seed ^ 0x42415250ULL, rDir.x * 9.0, rDir.y * 9.0, rDir.z * 9.0 - driftPhase * 0.35);
            const double eddyEnv = 0.42 + 0.58 * std::exp(-std::pow((std::abs(sinL) - 0.50) / 0.38, 2.0));
            const double thermalBaro = -coriolisSign * 1.6e-6 * std::clamp((seaTemp[idx] - zonalSeaTemp[size_t(j)]) / 12.0, -1.5, 1.5);
            const double drag = frictionRate * (1.0 + 0.65 * air.landMask[idx] + air.orography[idx] / 4500.0);
            zeta += dt * (jetRelaxRate * (jetTarget - zeta)
                        + eddyForceRate * (5.6e-5 * baroEddy * eddyEnv + thermalBaro)
                        - drag * zeta);
            zeta = std::clamp(zeta, -5.8e-5, 5.8e-5);
            nextVort[idx] = zeta;

            // Radiative equilibrium temperature from real S2 Sun direction!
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

            // Local horizontal potential-temperature gradient -> frontal lifting along warm/cold air-mass boundaries!
            const int im = (i + nLon - 1) % nLon;
            const int ip = (i + 1) % nLon;
            const double dTdx = (seaTemp[size_t(j) * size_t(nLon) + size_t(ip)]
                               - seaTemp[size_t(j) * size_t(nLon) + size_t(im)]) / std::max(0.25, 2.0 * cosL * (2.0 * std::numbers::pi / double(nLon)));
            const double dTdy = (seaTemp[size_t(jm) * size_t(nLon) + size_t(i)]
                               - seaTemp[size_t(jp) * size_t(nLon) + size_t(i)]) / dLatSpan;
            const double frontStrength = std::clamp((std::hypot(dTdx, dTdy) - 30.0) / 38.0, 0.0, 1.0);

            // Synoptic vertical motion dominated by 3D Rossby cyclones, fronts, patchy MJO convective clusters &
            // discrete anticyclonic gyres (NO permanent horizontal equatorial cloud belt or subtropical moat!).
            const double zetaEddy = zeta - zonalVort[size_t(j)];
            const double cycLift = std::clamp((coriolisSign * zetaEddy) / 1.5e-5, -1.15, 1.15);
            const double tAnom = (tNow + LapseRate * air.orography[idx]) - zonalSeaTemp[size_t(j)];
            const double thermalLift = std::clamp(tAnom / 16.0, -0.5, 0.5) * (0.4 + 0.6 * air.landMask[idx]);
            const double eddyPatch = gradientNoise3(seed ^ 0x4D4A4F31ULL, rDir.x * 4.2 + driftPhase * 0.3, rDir.y * 4.2, rDir.z * 4.2);
            const double itczWave = 0.28 * baroEddy + 0.14 * std::clamp(tAnom / 12.0, -1.0, 1.0);
            const double gyreMask = std::pow(std::clamp(0.55 - 0.95 * eddyPatch, 0.0, 1.0), 1.4);
            const double mjoCluster = std::pow(std::clamp(0.40 + 1.15 * eddyPatch + 0.55 * baroEddy, 0.0, 1.0), 1.8);
            const double hadleySub = std::exp(-std::pow((std::abs(sinL + itczWave) - 0.44) / 0.22, 2.0))
                                   * gyreMask * std::clamp(0.75 - 0.50 * cycLift - 0.35 * thermalLift, 0.0, 1.0);
            const double itczLift = std::exp(-std::pow((sinL + itczWave) / 0.22, 2.0))
                                  * mjoCluster * std::clamp(0.55 + 0.45 * thermalLift, 0.0, 1.0);
            const double oroLift = std::clamp((air.orography[idx] - oroDep) / 850.0, -1.0, 1.0);
            const double vertMotion = std::clamp(
                0.96 * cycLift + 0.44 * frontStrength + 0.22 * itczLift - 0.26 * hadleySub + 0.65 * oroLift + 0.28 * thermalLift + 0.48 * baroEddy,
                -1.2, 1.2);
            vertMotionGrid[idx] = vertMotion;
            advMoist[idx] = std::max(0.0, sampleGrid(b, air.moisture, dLat, dLon));

            // True synoptic sea-level pressure: dominated by closed EDDY cyclones (L) & anticyclones (H)
            // + local land-sea thermal anomalies (NOT a pole-to-equator horizontal scarf!).
            const double psiEddy = air.stream[idx] - zonalStream[size_t(j)];
            const double pEddyGeo = AirDensity * f * psiEddy * 0.18;
            const double pVortCore = -860.0 * cycLift;
            const double pThermal = -85.0 * tAnom;
            const double pSubtrop = 220.0 * hadleySub - 200.0 * itczLift;
            air.pressure[idx] = std::clamp(SeaPressure + pEddyGeo + pVortCore + pThermal + pSubtrop, 96500.0, 104200.0);

            // Carry semi-Lagrangian cloud & dust advection into the hydrologic pass below.
            nextCloud[idx] = sampleGrid(b, air.cloudCover, dLat, dLon);
            nextDust[idx] = sampleGrid(b, air.dust, dLat, dLon);
        }
    }

    // 3b. Conservative multiplicative mass-fixer on semi-Lagrangian vapour advection (Rasch & Williamson 1990)
    //     followed by closed two-way hydrologic transfers across ocean, vapour, snowpack, soil & surface water (DREV-014).
    double postAdvVapourKg = 0.0;
    for (int j = 0; j < nLat; ++j) {
        const double cellArea = b.weight[size_t(j)] * areaScale;
        for (int i = 0; i < nLon; ++i) postAdvVapourKg += advMoist[size_t(j) * size_t(nLon) + size_t(i)] * cellArea;
    }
    if (postAdvVapourKg > 1e-12 && preAdvVapourKg > 0.0) {
        const double fixer = preAdvVapourKg / postAdvVapourKg;
        for (double& v : advMoist) v *= fixer;
    } else if (preAdvVapourKg > 0.0) {
        advMoist = air.moisture;
    }

    double deltaOceanKg = 0.0;
    double vapourMassKg = 0.0, snowMassKg = 0.0, surfaceMassKg = 0.0, soilMassKg = 0.0;
    constexpr double SoilCapKgM2 = 180.0;
    for (int j = 0; j < nLat; ++j) {
        const double cellArea = b.weight[size_t(j)] * areaScale;
        const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
        for (int i = 0; i < nLon; ++i) {
            const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
            const double lon = 2.0 * std::numbers::pi * double(i) / double(nLon);
            const Vec3 uDir{cosL * std::cos(lon), cosL * std::sin(lon), sinL};
            const double tNow = nextTemp[idx];
            const double cap = vapourCapacity(tNow);
            const double speed = std::hypot(air.eastWind[idx], air.northWind[idx]);
            const double evapSpd = std::min(speed, 16.0);
            const double vertMotion = vertMotionGrid[idx];
            const double oceanShare = std::clamp(1.0 - air.landMask[idx], 0.0, 1.0);
            const double landShare = 1.0 - oceanShare;

            double m = advMoist[idx];
            double snow = air.snowpack[idx];
            double soil = air.soilMoisture[idx];
            double surf = air.surfaceWater[idx];

            // Two-way evaporation: ocean evap debits oceanMassKg; land ET draws strictly from surfaceWater & soilMoisture.
            if (planet.surfaceWater > 0.0 && oceanShare > 0.0 && air.waterLedger.oceanMassKg + deltaOceanKg > 0.0) {
                const double potOcean = oceanShare * 0.90e-6 * (4.8 + 0.35 * evapSpd) * std::max(0.0, 0.87 * cap - m) * dt;
                const double availOcean = std::max(0.0, air.waterLedger.oceanMassKg + deltaOceanKg) / cellArea;
                const double oceanEvap = std::min(potOcean, availOcean);
                m += oceanEvap;
                deltaOceanKg -= oceanEvap * cellArea;
            }
            if (landShare > 0.0) {
                const double potLand = landShare * 1.4e-7 * (3.0 + 0.35 * evapSpd) * std::max(0.0, 0.54 * cap - m) * dt;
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
                condensed = (m - onset) * (1.0 - std::exp(-dt / 9000.0));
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

            // Deposit precipitation into ocean + land snowpack/soil/surface reservoirs with zero mass leak.
            const double toOcean = condensed * oceanShare;
            deltaOceanKg += toOcean * cellArea;
            const double landPrecip = condensed - toOcean;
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

            // River runoff & groundwater baseflow return excess land water conservatively to the ocean.
            if (surf > 0.0) {
                const double runoff = surf * (1.0 - std::exp(-dt / (3.0 * 86400.0)));
                surf -= runoff;
                deltaOceanKg += runoff * cellArea;
            }
            if (soil > 40.0 * landShare) {
                const double baseflow = (soil - 40.0 * landShare) * (1.0 - std::exp(-dt / (14.0 * 86400.0)));
                soil -= baseflow;
                deltaOceanKg += baseflow * cellArea;
            }

            nextMoist[idx] = m;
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
            const double cEq = std::clamp(std::pow(rawCov, 1.08) + rainBoost, 0.0, 1.0);
            const double cAdv = nextCloud[idx];
            const double cTau = cEq > cAdv ? (9.0 * 3600.0) : (13.0 * 3600.0);
            nextCloud[idx] = std::clamp(cAdv + (cEq - cAdv) * (1.0 - std::exp(-dt / cTau)), 0.0, 1.0);

            // Dust / sea-salt aerosol source & washout.
            double d = nextDust[idx];
            const double arid = air.landMask[idx] * std::max(0.0, 1.0 - rh * 1.4);
            if (arid > 0.1 && speed > 6.0) d += 1.5e-12 * arid * (speed - 6.0) * (speed - 6.0) * dt;
            d *= std::exp(-dt * (1.0 / (4.0 * 86400.0) + 600.0 * rain));
            nextDust[idx] = std::max(1e-9, d);
        }
    }
    air.waterLedger.oceanMassKg += deltaOceanKg;
    air.waterLedger.vapourMassKg = vapourMassKg;
    air.waterLedger.snowpackMassKg = snowMassKg;
    air.waterLedger.surfaceMassKg = surfaceMassKg;
    air.waterLedger.soilMassKg = soilMassKg;

    // 4. Transform vorticity back to spectral space & apply exact analytic Rossby-Haurwitz rotation exp(+i ω_R dt)
    //    together with exact analytic hyperdamping exp(-ν k⁴ dt) (unitary & unconditionally stable for all dt!).
    toSpectral(b, nextVort, air.zetaRe, air.zetaIm);
    air.zetaRe[0] = 0.0;
    air.zetaIm[0] = 0.0;
    for (int k = 1; k < b.modes; ++k) {
        const int l = b.modeL[size_t(k)];
        const int m = b.modeM[size_t(k)];
        const double damp = std::exp(-HyperViscosity * b.lapSq[size_t(k)] * dt);
        const double re = air.zetaRe[size_t(k)] * damp;
        const double im = air.zetaIm[size_t(k)] * damp;
        if (m > 0 && l > 0) {
            const double theta = (2.0 * air.rotation * double(m) / double(l * (l + 1))) * dt;
            const double c = std::cos(theta);
            const double s = std::sin(theta);
            air.zetaRe[size_t(k)] = re * c - im * s;
            air.zetaIm[size_t(k)] = re * s + im * c;
        } else {
            air.zetaRe[size_t(k)] = re;
            air.zetaIm[size_t(k)] = im;
        }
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
    air.cloudCover.swap(nextCloud);
    air.dust.swap(nextDust);
    stepStormSystems(air, planet, dt, instant.seconds + dt);
    air.timeSeconds += dt;
}

AirSample sampleSpectralAir(const SpectralAir& air, Vec3 unitDir, double altitude) {
    const Vec3 u = normalized(unitDir);
    const double lat = std::asin(std::clamp(u.z, -1.0, 1.0));
    const double lon = std::atan2(u.y, u.x);
    const SpectralBasis& b = air.basis;

    const StormContribution storm = sampleStormSystems(air, u);
    const double uEast = sampleGrid(b, air.eastWind, lat, lon) + storm.dEast;
    const double vNorth = sampleGrid(b, air.northWind, lat, lon) + storm.dNorth;
    const SurfaceFrame frame = geographicFrame(u);
    const double surfOro = sampleGrid(b, air.orography, lat, lon);
    // Physical Ekman/surface boundary-layer wind profile: surface drag damps free-troposphere jet winds near the
    // ground (agl -> 0) and ramps smoothly to full jet speed aloft (agl >= 1.5 km), with a Cat-5 physical cap.
    const double dAlt = altitude - surfOro;
    const double agl = std::max(0.0, dAlt);
    const double blScale = 0.34 + 0.66 * std::clamp(agl / 1500.0, 0.0, 1.0);
    const double rawSpeed = std::hypot(uEast, vNorth);
    const double jetCap = rawSpeed > 68.0 ? 68.0 / rawSpeed : 1.0;
    const double windScale = blScale * jetCap * std::clamp(0.85 + 0.25 * (altitude / 4000.0), 0.75, 1.8);

    const double surfT = sampleGrid(b, air.temperature, lat, lon);
    // Signed elevation difference warms carved valleys lying below coarse T42 orography instead of freezing them!
    const double temp = std::max(185.0, surfT - LapseRate * dAlt);
    const double surfP = std::clamp(sampleGrid(b, air.pressure, lat, lon) + storm.dPressurePa, 93000.0, 104800.0);
    const double pressure = surfP * std::exp(-altitude / ScaleHeight);
    const double moist = sampleGrid(b, air.moisture, lat, lon);
    const double baseRh = std::clamp(moist / std::max(0.1, vapourCapacity(surfT)), 0.0, 1.0);
    const double rh = std::clamp(baseRh + storm.cloudWeight * (storm.cloudTarget > 0.5 ? 0.28 : -0.18), 0.05, 1.0);
    // Single authoritative precipitation flux (storm condensation already drawn conservatively in stepSpectralAir; DREV-014).
    const double precip = sampleGrid(b, air.precipitation, lat, lon);
    const double snowShare = std::clamp((275.15 - temp) / 4.0, 0.0, 1.0);
    const double baseCloud = sampleGrid(b, air.cloudCover, lat, lon);
    const double cloudCover = std::clamp(baseCloud + (storm.cloudTarget - baseCloud) * storm.cloudWeight, 0.0, 1.0);

    AirSample out;
    out.wind = (frame.first * uEast + frame.second * vNorth) * windScale;
    out.temperature = temp;
    out.pressure = pressure;
    out.seaLevelPressure = surfP;
    out.humidity = rh;
    out.precipitation = precip;
    out.snowShare = snowShare;
    out.cloudCover = cloudCover;
    out.dust = sampleGrid(b, air.dust, lat, lon) * std::exp(-std::max(0.0, altitude) / 3000.0);
    out.snowpack = air.snowpack.empty() ? 0.0 : sampleGrid(b, air.snowpack, lat, lon);
    out.soilMoisture = air.soilMoisture.empty() ? 0.0 : sampleGrid(b, air.soilMoisture, lat, lon);
    out.surfaceWater = air.surfaceWater.empty() ? 0.0 : sampleGrid(b, air.surfaceWater, lat, lon);
    return out;
}

std::vector<uint8_t> packGlobalWeatherMap(const SpectralAir& air) {
    const SpectralBasis& b = air.basis;
    const int W = GlobalWeatherWidth;
    const int H = GlobalWeatherLatRows;
    std::vector<uint8_t> out(size_t(W) * size_t(GlobalWeatherHeight) * 4u, 0u);
    auto toByte = [](double v) -> uint8_t {
        return uint8_t(std::clamp(std::lround(std::clamp(v, 0.0, 1.0) * 255.0), 0L, 255L));
    };
    const int nLat = b.nLat, nLon = b.nLon;
    for (int j = 0; j < H; ++j) {
        const double lat = 0.5 * std::numbers::pi - ((double(j) + 0.5) / double(H)) * std::numbers::pi;
        const double sinL = std::sin(lat);
        const double coriolisSign = std::tanh(sinL / 0.18);
        // Hoist latitude bracket lookup once per row instead of 7 x 128 = 896 binary searches per row!
        int j0 = 0, j1 = 0;
        double ty = 0.0;
        if (lat >= b.lat.front()) {
            j0 = j1 = 0;
        } else if (lat <= b.lat.back()) {
            j0 = j1 = nLat - 1;
        } else {
            int lo = 0, hi = nLat - 1;
            while (hi - lo > 1) {
                const int mid = (lo + hi) >> 1;
                if (b.lat[size_t(mid)] >= lat) lo = mid;
                else hi = mid;
            }
            j0 = lo, j1 = hi;
            ty = (b.lat[size_t(j0)] - lat) / std::max(1e-12, b.lat[size_t(j0)] - b.lat[size_t(j1)]);
        }
        const size_t row0 = size_t(j0) * size_t(nLon);
        const size_t row1 = size_t(j1) * size_t(nLon);
        for (int i = 0; i < W; ++i) {
            const double lon = -std::numbers::pi + ((double(i) + 0.5) / double(W)) * (2.0 * std::numbers::pi);
            double uLon = lon < 0.0 ? lon + 2.0 * std::numbers::pi : lon;
            const double fi = uLon * double(nLon) / (2.0 * std::numbers::pi);
            const int i0 = int(std::floor(fi)) % nLon;
            const int i1 = (i0 + 1) % nLon;
            const double tx = fi - std::floor(fi);
            const double w00 = (1.0 - tx) * (1.0 - ty);
            const double w10 = tx * (1.0 - ty);
            const double w01 = (1.0 - tx) * ty;
            const double w11 = tx * ty;
            const size_t idx00 = row0 + size_t(i0), idx10 = row0 + size_t(i1);
            const size_t idx01 = row1 + size_t(i0), idx11 = row1 + size_t(i1);
            const auto lerp4 = [&](const std::vector<double>& f) {
                return f[idx00] * w00 + f[idx10] * w10 + f[idx01] * w01 + f[idx11] * w11;
            };

            const double cosL = std::cos(lat);
            const Vec3 uDir{cosL * std::cos(lon), cosL * std::sin(lon), sinL};
            const StormContribution st = sampleStormSystems(air, uDir);

            const double baseCloud = lerp4(air.cloudCover);
            const double cloud = std::clamp(baseCloud + (st.cloudTarget - baseCloud) * st.cloudWeight, 0.0, 1.0);
            // Match authoritative sampleSpectralAir precipitation 1:1 (DREV-014).
            const double precipMmH = std::max(0.0, lerp4(air.precipitation) * 3.6e6);
            const double presHpa = std::clamp((lerp4(air.pressure) + st.dPressurePa) * 0.01, 930.0, 1050.0);
            const double tempK = lerp4(air.temperature);
            const double moist = lerp4(air.moisture);
            const double rh = std::clamp(moist / std::max(0.1, vapourCapacity(tempK)) + st.cloudWeight * 0.2, 0.0, 1.0);
            const double uEast = lerp4(air.eastWind) + st.dEast;
            const double vNorth = lerp4(air.northWind) + st.dNorth;
            const double cycVort = coriolisSign * lerp4(air.vorticity) + st.vorticity;

            const size_t topIdx = (size_t(j) * size_t(W) + size_t(i)) * 4u;
            out[topIdx + 0] = toByte(cloud);
            out[topIdx + 1] = toByte(std::sqrt(std::clamp(precipMmH / 24.0, 0.0, 1.0)));
            out[topIdx + 2] = toByte((presHpa - 930.0) / 120.0);
            out[topIdx + 3] = toByte(rh);

            const size_t botIdx = (size_t(j + H) * size_t(W) + size_t(i)) * 4u;
            out[botIdx + 0] = toByte(uEast / 130.0 + 0.5);
            out[botIdx + 1] = toByte(vNorth / 130.0 + 0.5);
            out[botIdx + 2] = toByte(((tempK - 273.15) + 45.0) / 90.0);
            out[botIdx + 3] = toByte(cycVort / 1.2e-4 + 0.5);
        }
    }
    return out;
}

} // namespace derivean::sim
