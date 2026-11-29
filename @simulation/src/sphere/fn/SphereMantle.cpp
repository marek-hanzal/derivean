#include "sphere/fn/SphereMantle.hpp"
#include "core/fn/Exact.hpp"

#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Hash.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "planet/constant/Scale.hpp"
#include "planet/fn/Heat.hpp"
#include "sphere/fn/SpectralBasis.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double EarthOmegaNow = 2.0 * std::numbers::pi / 86400.0;   // rad/s
constexpr double MaxMantleAnomaly = 320.0;                           // K
constexpr double MaxMantleSpeed = 0.032;                             // m/yr (exact Earth ~3.2 cm/yr continental drift!)

double sampleScalar(const SpectralBasis& b, const std::vector<double>& field, double lat, double lon) {
    const int nLat = b.nLat, nLon = b.nLon;
    double l = std::fmod(lon, 2.0 * std::numbers::pi);
    if (l < 0) l += 2.0 * std::numbers::pi;
    const double fi = l / (2.0 * std::numbers::pi) * double(nLon);
    const int i0 = int(std::floor(fi)) % nLon;
    const int i1 = (i0 + 1) % nLon;
    const double wi = fi - std::floor(fi);

    int j0 = 0;
    while (j0 + 1 < nLat && b.lat[size_t(j0 + 1)] > lat) ++j0;
    const int j1 = std::min(j0 + 1, nLat - 1);
    const double dLat = b.lat[size_t(j0)] - b.lat[size_t(j1)];
    const double wj = dLat > 1e-12 ? std::clamp((b.lat[size_t(j0)] - lat) / dLat, 0.0, 1.0) : 0.0;

    const double v00 = field[size_t(j0) * size_t(nLon) + size_t(i0)];
    const double v10 = field[size_t(j0) * size_t(nLon) + size_t(i1)];
    const double v01 = field[size_t(j1) * size_t(nLon) + size_t(i0)];
    const double v11 = field[size_t(j1) * size_t(nLon) + size_t(i1)];
    return (v00 * (1.0 - wi) + v10 * wi) * (1.0 - wj) + (v01 * (1.0 - wi) + v11 * wi) * wj;
}

void departureOnSphere(double lat, double lon, double uEast, double vNorth, double dtYears, double& dLat, double& dLon) {
    const double sinL = exact::sin(lat), cosL = exact::cos(lat);
    const double sinP = exact::sin(lon), cosP = exact::cos(lon);
    const Vec3 pos{cosL * cosP, cosL * sinP, sinL};
    const Vec3 east{-sinP, cosP, 0.0};
    const Vec3 north{-sinL * cosP, -sinL * sinP, cosL};
    const Vec3 dep = normalized(pos - (east * uEast + north * vNorth) * (dtYears / PlanetRadius));
    dLat = exact::asin(std::clamp(dep.z, -1.0, 1.0));
    dLon = exact::atan2(dep.y, dep.x);
}

void refreshMantleVelocity(SphereMantle& m) {
    const SpectralBasis& b = m.basis;
    const size_t total = size_t(b.nLat) * size_t(b.nLon);

    // 1. Poloidal velocity from Rayleigh-Bénard buoyancy: ∇²Φ = +α(Q) · θ (peaks at spherical degrees l = 2..6).
    std::vector<double> tRe, tIm;
    toSpectral(b, m.temp, tRe, tIm);
    tRe[0] = tIm[0] = 0.0;

    // Convective coupling scales with internal heat Q(t): Earth-like ~2-5 cm/yr plate speeds.
    const double alpha = 2.4e-10 * (0.45 + 0.55 * m.radiogenicHeat);   // (1/yr)/K
    std::vector<double> phiRe(static_cast<size_t>(b.modes), 0.0), phiIm(static_cast<size_t>(b.modes), 0.0);
    std::vector<double> divRe(static_cast<size_t>(b.modes), 0.0), divIm(static_cast<size_t>(b.modes), 0.0);
    for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
        for (int l = mOrd; l <= b.truncation; ++l) {
            const int k = spectralMode(b.truncation, l, mOrd);
            if (l == 0) continue;
            // Real Earth 2,900 km mantle shell excites spherical degrees l = 2..6 (6-10 tectonic plates & 4-6 continents!).
            const double band = exact::exp(-exact::pow((double(l) - 3.9) / 2.5, 2.0));
            const double l1Damp = l == 1 ? 0.45 : 1.0;
            const double gain = alpha * l1Damp * (0.14 + 1.10 * band);
            divRe[size_t(k)] = tRe[size_t(k)] * gain;
            divIm[size_t(k)] = tIm[size_t(k)] * gain;
            phiRe[size_t(k)] = divRe[size_t(k)] * b.lapInv[size_t(k)];
            phiIm[size_t(k)] = divIm[size_t(k)] * b.lapInv[size_t(k)];
        }
    }
    toGrid(b, divRe, divIm, m.divergence);

    std::vector<double> uPol, vPol, uTor, vTor;
    gradFromScalar(b, phiRe, phiIm, uPol, vPol);

    // 2. Toroidal velocity from Coriolis + viscosity-gradient vorticity: ∇²Ψ = ζ_m.
    std::vector<double> psiRe(static_cast<size_t>(b.modes), 0.0), psiIm(static_cast<size_t>(b.modes), 0.0);
    for (int k = 1; k < b.modes; ++k) {
        psiRe[size_t(k)] = m.vortRe[size_t(k)] * b.lapInv[size_t(k)];
        psiIm[size_t(k)] = m.vortIm[size_t(k)] * b.lapInv[size_t(k)];
    }
    windFromStream(b, psiRe, psiIm, uTor, vTor);

    m.velEast.resize(total);
    m.velNorth.resize(total);
    for (size_t i = 0; i < total; ++i) {
        double u = uPol[i] + uTor[i];
        double v = vPol[i] + vTor[i];
        const double sp = exact::hypot(u, v);
        if (sp > MaxMantleSpeed) {
            const double s = MaxMantleSpeed / sp;
            u *= s, v *= s;
        }
        m.velEast[i] = u;
        m.velNorth[i] = v;
    }
}

void updateDeepTimeState(SphereMantle& m, double timeYears, bool hasOcean) {
    const double secondsPerDay = std::max(14400.0, solarDay(deepTimeAt(timeYears).siderealDay));
    m.dayHours = secondsPerDay / 3600.0;
    m.omega = 2.0 * std::numbers::pi / secondsPerDay;
    m.radiogenicHeat = radiogenicHeatAt(timeYears);
    // Liquid water hydrates faults and lowers lithospheric yield stress (enabling mobile-lid plates).
    m.yieldStress = hasOcean ? 0.55 : 1.35;
}

} // namespace

double radiogenicHeatAt(double timeYears) {
    // Radiogenic + primordial internal heat declines from ~4x present in early Hadean to ~1x at 4.6 Ga.
    return 0.72 + 3.28 * exact::exp(-std::max(0.0, timeYears) / 1.85e9);
}

SphereMantle makeSphereMantle(uint64_t seed, double timeYears, int truncation) {
    SphereMantle m;
    m.basis = makeSpectralBasis(truncation);
    const SpectralBasis& b = m.basis;
    const size_t total = size_t(b.nLat) * size_t(b.nLon);
    m.temp.assign(total, 0.0);
    m.vorticity.assign(total, 0.0);
    m.vortRe.assign(static_cast<size_t>(b.modes), 0.0);
    m.vortIm.assign(static_cast<size_t>(b.modes), 0.0);
    updateDeepTimeState(m, timeYears, timeYears >= RainStart);

    // Seed ONLY smooth primordial spherical-harmonic thermal & spin perturbations from `seed` (zero Voronoi!).
    // Poloidal-dominated l = 1..7 mantle cells matching Earth's 2,900 km mantle shell aspect ratio.
    constexpr double AmpByL[8] = {0.0, 42.0, 92.0, 130.0, 125.0, 95.0, 62.0, 36.0};
    std::vector<double> tRe(static_cast<size_t>(b.modes), 0.0), tIm(static_cast<size_t>(b.modes), 0.0);
    const uint64_t tSeed = stream(seed, 0x4d414e54);   // "MANT"
    const uint64_t vSeed = stream(seed, 0x564f5254);   // "VORT"
    for (int mOrd = 0; mOrd <= std::min(7, b.truncation); ++mOrd) {
        for (int l = std::max(1, mOrd); l <= std::min(7, b.truncation); ++l) {
            const int k = spectralMode(b.truncation, l, mOrd);
            // Weight m=0 (purely zonal lat-ring) down to 0.65 so 3D convection stays isotropic (both N-S & E-W continents!).
            const double amp = AmpByL[l] * (mOrd == 0 ? 0.65 : 1.0);
            tRe[size_t(k)] = ranged(hash(tSeed, l, mOrd, 1), -amp, amp);
            if (mOrd > 0) tIm[size_t(k)] = ranged(hash(tSeed, l, mOrd, 2), -amp, amp);
            const double vAmp = 1.1e-8 / exact::pow(double(l), 1.25);
            m.vortRe[size_t(k)] = ranged(hash(vSeed, l, mOrd, 1), -vAmp, vAmp);
            if (mOrd > 0) m.vortIm[size_t(k)] = ranged(hash(vSeed, l, mOrd, 2), -vAmp, vAmp);
        }
    }
    toGrid(b, tRe, tIm, m.temp);
    toGrid(b, m.vortRe, m.vortIm, m.vorticity);
    refreshMantleVelocity(m);
    return m;
}

void stepSphereMantle(SphereMantle& m,
                      const std::vector<double>& blanketing,
                      const std::vector<double>& slabCooling,
                      const std::vector<double>& torque,
                      double timeYears,
                      double dtYears,
                      bool hasOcean) {
    if (dtYears <= 0.0) return;
    updateDeepTimeState(m, timeYears, hasOcean);
    const SpectralBasis& b = m.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);

    // Rotation factor Ω(t) / Ω_now: ~3-4x stronger Coriolis vortices during fast-spinning Hadean!
    const double rotRatio = m.omega / EarthOmegaNow;
    const double growthRate = (0.38 + 0.55 * m.radiogenicHeat) / (190.0 * Myr);   // Rayleigh-Bénard instability
    const double dampRate = 1.0 / (250.0 * Myr);
    const double vortDrag = 1.0 / (55.0 * Myr);
    // Solid silicate mantle has Rossby ~ 1e-20: toroidal motion comes from lateral viscosity torque, not zonal Rossby jets!
    const double coriolisCoupling = 0.015 * rotRatio;

    std::vector<double> nextTemp(total), nextVort(total);
    for (int j = 0; j < nLat; ++j) {
        const double lat = b.lat[size_t(j)], sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
        for (int i = 0; i < nLon; ++i) {
            const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
            const double lon = 2.0 * std::numbers::pi * double(i) / double(nLon);
            double dLat = lat, dLon = lon;
            // Advect thermal anomalies at 0.55x surface speed so plumes overturn & reorganize rather than streaking!
            departureOnSphere(lat, lon, m.velEast[idx] * 0.55, m.velNorth[idx] * 0.55, dtYears, dLat, dLon);

            // Advected thermal anomaly + Rayleigh-Bénard self-amplification + strong Wilson-cycle overturn.
            double theta = sampleScalar(b, m.temp, dLat, dLon);
            const double blanket = idx < blanketing.size() ? blanketing[idx] : 0.0;
            const double slab = idx < slabCooling.size() ? slabCooling[idx] : 0.0;
            const double rbDrive = growthRate * theta * (1.0 - (theta * theta) / (210.0 * 210.0));
            // Strong blanketing & cold slab sinking cause mantle convection cells to reorganize every ~350 Myr!
            const double blanketHeat = (blanket * 340.0 - 55.0 * (1.0 - blanket)) * (0.4 + 0.6 * m.radiogenicHeat) / (105.0 * Myr);
            const double coldSink = slab * 440.0 / (85.0 * Myr);
            theta += dtYears * (rbDrive + blanketHeat - coldSink - dampRate * theta);
            nextTemp[idx] = std::clamp(theta, -MaxMantleAnomaly, MaxMantleAnomaly);

            // Toroidal vorticity driven primarily by lateral viscosity-gradient torque (isotropic in 3D, no equatorial stretching!).
            double zeta = sampleScalar(b, m.vorticity, dLat, dLon);
            const double coriolis = -coriolisCoupling * sinL * m.divergence[idx] / (45.0 * Myr);
            const double viscTorque = idx < torque.size() ? torque[idx] : 0.0;
            zeta += dtYears * (coriolis + viscTorque - vortDrag * zeta);
            nextVort[idx] = std::clamp(zeta, -2.5e-7, 2.5e-7);
        }
    }

    // Spectral hyperdiffusion removes grid-scale noise while preserving long-wavelength l=2..8 convection cells.
    std::vector<double> tRe, tIm;
    toSpectral(b, nextTemp, tRe, tIm);
    toSpectral(b, nextVort, m.vortRe, m.vortIm);
    tRe[0] = tIm[0] = 0.0;
    m.vortRe[0] = m.vortIm[0] = 0.0;
    const double diffScale = 1.2e-10 * dtYears / Myr;
    for (int k = 1; k < b.modes; ++k) {
        // lapSq is (l(l+1)/R²)²; rescale to dimensionless (l(l+1))² keeping l=2..9 active and asymmetric.
        const double l2 = -1.0 / (b.lapInv[size_t(k)] / (PlanetRadius * PlanetRadius));
        const double dampT = exact::exp(-diffScale * l2 * l2 * 4.5e2);
        const double dampV = exact::exp(-diffScale * l2 * l2 * 6.0e2);
        tRe[size_t(k)] *= dampT;
        tIm[size_t(k)] *= dampT;
        m.vortRe[size_t(k)] *= dampV;
        m.vortIm[size_t(k)] *= dampV;
    }
    toGrid(b, tRe, tIm, m.temp);
    toGrid(b, m.vortRe, m.vortIm, m.vorticity);
    // Derived divergence and winds describe the end of the step, like the evolved temperatures.
    updateDeepTimeState(m, timeYears + dtYears, hasOcean);
    refreshMantleVelocity(m);
}

MantleSample sampleMantleAt(const SphereMantle& m, Vec3 unitDir) {
    const Vec3 u = normalized(unitDir);
    const double lat = exact::asin(std::clamp(u.z, -1.0, 1.0));
    const double lon = exact::atan2(u.y, u.x);
    const SurfaceFrame f = geographicFrame(u);
    const double ue = sampleScalar(m.basis, m.velEast, lat, lon);
    const double vn = sampleScalar(m.basis, m.velNorth, lat, lon);
    return {
        sampleScalar(m.basis, m.temp, lat, lon),
        f.first * ue + f.second * vn,
        sampleScalar(m.basis, m.divergence, lat, lon),
        sampleScalar(m.basis, m.vorticity, lat, lon),
    };
}

} // namespace derivean::sim
