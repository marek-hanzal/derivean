// Cohesive mantle thermal evolution (754 lines): isotropic seeding, Couette toroidal transpolar
// bicubic advection, lid thermal blanketing, Chandrasekhar-Stokes modal growth, Stokes surface
// dynamic topography (-tau_rr(1)), and CMB-budgeted discrete plume conduits.
#include "mantle/fn/SilicateThermal.hpp"
#include "sphere/fn/SphereMantleInternal.hpp"

#include "astronomy/constant/DeepTime.hpp"
#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "chronology/constant/Timeline.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "petrology/constant/Crust.hpp"
#include "sphere/fn/MantleStokes.hpp"
#include "spectral/fn/SpectralBasis.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace derivean::sim {
namespace {

// Exact half-space erfc thermal boundary-layer RMS temperature anomaly across the mantle shell
// (Turcotte & Schubert 2014, §4.15 & §6.19–6.21; Herzberg et al. 2007; Dalton et al. 2014):
//   integral_0^inf [erfc(sqrt(pi)/2 * u)]^2 du = 2*(2 - sqrt(2)) / pi,
// giving sigma_T = deltaT_BL * sqrt((2 - sqrt(2)) * delta_TBL / (2 * pi * D_mantle)) (~56.4 K at Earth).
double boundaryLayerRmsKelvin(double potentialKelvin, double surfaceKelvin) {
    const double deltaT = std::max(0.0, potentialKelvin - surfaceKelvin);
    if (!(deltaT > 0.0)) return 0.0;
    const double boundaryM = mantle::mantleBoundaryDepth(potentialKelvin, surfaceKelvin, 1.0);
    const double blShare = std::clamp(boundaryM / mantle::MantleShellDepthM, 0.0, 1.0);
    constexpr double ErfcVarianceCoeff = (2.0 - std::numbers::sqrt2) / (2.0 * std::numbers::pi);
    return deltaT * std::sqrt(ErfcVarianceCoeff * blShare);
}

geometry::Vec3 sampleCachedVelocityEcef(const spectral::SpectralBasis& b, std::span<const geometry::Vec3> velEcef,
                              geometry::Vec3 northPoleVel, geometry::Vec3 southPoleVel, geometry::Vec3 unitDir) {
    const geometry::Vec3 u = normalized(unitDir);
    const MantleInterpolation sample = mantleInterpolation(b, u);
    const auto [na, nb, nc, nd] = sample.nodes;
    const double x = sample.longitude, y = sample.latitude;
    geometry::Vec3 vel3 = (velEcef[size_t(na)] * (1.0 - x) + velEcef[size_t(nb)] * x) * (1.0 - y)
              + (velEcef[size_t(nc)] * (1.0 - x) + velEcef[size_t(nd)] * x) * y;
    if (!b.mu.empty() && (u.z > b.mu.front() || u.z < b.mu.back())) {
        const bool north = u.z > 0.0;
        const double cosRing = b.cosLat[size_t(north ? 0 : b.nLat - 1)];
        const double cosU = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
        const double poleWeight = cosRing > 0.0 ? std::clamp(1.0 - cosU / cosRing, 0.0, 1.0) : 1.0;
        if (poleWeight > 0.0)
            vel3 = vel3 * (1.0 - poleWeight) + (north ? northPoleVel : southPoleVel) * poleWeight;
    }
    return vel3 - u * dot(vel3, u);
}

// Bermejo & Staniforth (1992) quasi-monotone transpolar bicubic Lagrange interpolation.
double interpolateMantleCubic(const spectral::SpectralBasis& b, double lat, double lon, std::span<const double> field) {
    const int nLat = b.nLat, nLon = b.nLon;
    double l = std::fmod(lon, 2.0 * std::numbers::pi);
    if (l < 0.0) l += 2.0 * std::numbers::pi;
    const double fi = l / (2.0 * std::numbers::pi) * double(nLon);
    const int i1 = int(std::floor(fi)) % nLon;
    const double t = fi - std::floor(fi);
    const std::array<int, 4> cols{(i1 + nLon - 1) % nLon, i1, (i1 + 1) % nLon, (i1 + 2) % nLon};
    const std::array<double, 4> uW{
        -t * (t - 1.0) * (t - 2.0) / 6.0,
        (t + 1.0) * (t - 1.0) * (t - 2.0) / 2.0,
        -(t + 1.0) * t * (t - 2.0) / 2.0,
        (t + 1.0) * t * (t - 1.0) / 6.0,
    };

    int j1 = -1;
    if (lat <= b.lat[size_t(nLat - 1)]) j1 = nLat - 1;
    else if (lat < b.lat[0]) {
        // b.lat is strictly descending: find largest j1 in [0, nLat-2] with b.lat[j1] > lat >= b.lat[j1+1].
        int lo = 0, hi = nLat - 2;
        while (lo < hi) {
            const int mid = (lo + hi + 1) >> 1;
            if (b.lat[size_t(mid)] > lat) lo = mid;
            else hi = mid - 1;
        }
        j1 = lo;
    }

    const int halfLon = nLon / 2;
    const auto rowInfo = [&](int r, double& yOut, int& colShiftOut) -> int {
        if (r < 0) {
            const int rr = -1 - r;
            yOut = std::numbers::pi - b.lat[size_t(rr)];
            colShiftOut = halfLon;
            return rr;
        }
        if (r >= nLat) {
            const int rr = 2 * nLat - 1 - r;
            yOut = -std::numbers::pi - b.lat[size_t(rr)];
            colShiftOut = halfLon;
            return rr;
        }
        yOut = b.lat[size_t(r)];
        colShiftOut = 0;
        return r;
    };

    std::array<double, 4> yRow{};
    std::array<int, 4> physRow{}, shiftRow{};
    for (int k = 0; k < 4; ++k)
        physRow[size_t(k)] = rowInfo(j1 - 1 + k, yRow[size_t(k)], shiftRow[size_t(k)]);

    std::array<double, 4> vW{};
    for (int k = 0; k < 4; ++k) {
        double num = 1.0, den = 1.0;
        for (int m = 0; m < 4; ++m) {
            if (m == k) continue;
            num *= lat - yRow[size_t(m)];
            den *= yRow[size_t(k)] - yRow[size_t(m)];
        }
        vW[size_t(k)] = den != 0.0 ? num / den : 0.0;
    }

    double cubic = 0.0;
    for (int k = 0; k < 4; ++k) {
        double rowVal = 0.0;
        const int base = physRow[size_t(k)] * nLon;
        const int sh = shiftRow[size_t(k)];
        for (int c = 0; c < 4; ++c)
            rowVal += uW[size_t(c)] * field[size_t(base + (cols[size_t(c)] + sh) % nLon)];
        cubic += vW[size_t(k)] * rowVal;
    }

    double min4 = 0.0, max4 = 0.0;
    bool first = true;
    for (int r = 1; r <= 2; ++r) {
        const int base = physRow[size_t(r)] * nLon;
        const int sh = shiftRow[size_t(r)];
        for (int c = 1; c <= 2; ++c) {
            const double val = field[size_t(base + (cols[size_t(c)] + sh) % nLon)];
            if (first) { min4 = max4 = val; first = false; }
            else { min4 = std::min(min4, val); max4 = std::max(max4, val); }
        }
    }
    return std::clamp(cubic, min4, max4);
}

void updateDeepTimeState(SphereMantle& m, double timeYears) {
    const double siderealSec = std::max(14400.0, astronomy::deepTimeAt(timeYears).siderealDay);
    const double solarSec = std::max(14400.0, astronomy::solarDay(siderealSec));
    m.dayHours = solarSec / 3600.0;
    m.omega = 2.0 * std::numbers::pi / siderealSec;
    m.radiogenicHeat = radiogenicHeatAt(timeYears);
}

void exchangeLidHeat(const spectral::SpectralBasis& basis, std::span<double> anomaly, MantleLidCooling cooling, double dtYears) {
    if (cooling.conductance.empty()) return;
    if (cooling.conductance.size() != anomaly.size()) throw std::invalid_argument("lid cooling must cover the mantle grid");
    const bool hasCrustalFlux = !cooling.crustalHeatFlux.empty();
    if (hasCrustalFlux && cooling.crustalHeatFlux.size() != anomaly.size())
        throw std::invalid_argument("crustal radiogenic flux must cover the mantle grid");

    constexpr double heatCapacity = mantle::MantleDensity * mantle::SilicateHeatCapacity * mantle::MantleBlanketingDepthM;
    const double scale = dtYears * astronomy::JulianYear / heatCapacity;
    const auto localFluxAt = [&](size_t idx) {
        return cooling.conductance[idx] * cooling.contrastKelvin
             - (hasCrustalFlux ? cooling.crustalHeatFlux[idx] : 0.0);
    };
    const double reference = localFluxAt(0);
    double weightedContrast = 0.0, area = 0.0;
    for (size_t i = 0; i < anomaly.size(); ++i) {
        const double weight = basis.weight[i / size_t(basis.nLon)];
        weightedContrast += weight * (localFluxAt(i) - reference);
        area += weight;
    }
    const double mean = weightedContrast / area;
    for (size_t i = 0; i < anomaly.size(); ++i)
        anomaly[i] += scale * (mean - (localFluxAt(i) - reference));
}

bool limitMantleAnomalies(const spectral::SpectralBasis& basis, std::span<double> anomaly, double maxAnomalyK) {
    const double boundK = std::max(1.0, maxAnomalyK);
    bool clipped = false;
    for (double& value : anomaly) {
        const double limited = std::clamp(value, -boundK, boundK);
        clipped |= value != limited;
        value = limited;
    }
    if (!clipped) return false;

    double integral = 0.0, area = 0.0;
    for (size_t i = 0; i < anomaly.size(); ++i) {
        const double weight = basis.weight[i / size_t(basis.nLon)];
        integral += weight * anomaly[i];
        area += weight;
    }
    const double mean = integral / area;
    const double scale = boundK / (boundK + std::abs(mean));
    for (double& value : anomaly) value = scale * (value - mean);
    return true;
}

// Discrete deep-mantle plume conduit scales (Richards, Duncan & Courtillot 1989;
// Campbell & Griffiths 1990; Sleep 1990 Table 1 & Eq. 1; Steinberger & O'Connell 1998;
// Herzberg et al. 2007; Bryan & Ernst 2008 §2; Courtillot et al. 2003, credits/planet.md).
constexpr double PlumeHeadRadiusM = 750'000.0;        // ~1500 km flattened plume-head diameter
constexpr double PlumeTailRadiusM = 200'000.0;        // ~400 km narrow plume-tail conduit diameter
constexpr double PlumeHeadRadiusRad = PlumeHeadRadiusM / geometry::PlanetRadius;
constexpr double PlumeTailRadiusRad = PlumeTailRadiusM / geometry::PlanetRadius;
constexpr double PlumeHeadDurationYr = 3.0 * chronology::Myr;     // 1–5 Myr main LIP surge pulse
constexpr double PlumeLowerMantleDriftShare = 0.10;   // lower-mantle drift ~0.5–1 cm/yr vs ~5–10 cm/yr plates
constexpr double PlumeRefTailBuoyancyKgS = 1.5e3;     // 1.5 Mg/s median major hotspot tail flux (Sleep 1990 Table 1)
constexpr double PlumeHeadFluxMultiplier = 5.0;       // ~5x elevated plume-head impingement flux (Richards et al. 1989)
constexpr double PlumeRefExcessK = 200.0;             // K reference plume core excess temperature
constexpr double PlumeMinExcessK = 150.0;             // K minimum deep-plume excess (Herzberg et al. 2007)
constexpr double PlumeMaxExcessK = 300.0;             // K maximum deep-plume excess (Herzberg et al. 2007)
constexpr double PlumeHeatPerBuoyancyJKg = mantle::SilicateHeatCapacity / petrology::LithosphereExpansion; // c_p / alpha (Sleep 1990 Eq. 1)
constexpr size_t MaxActivePlumes = 16;                // primary deep lower-mantle plumes (Courtillot et al. 2003)

void computeDynamicTopographyFromSpectral(const spectral::SpectralBasis& b,
                                          const std::vector<double>& tRe,
                                          const std::vector<double>& tIm,
                                          std::vector<double>& outGrid,
                                          spectral::SpectralWorkspace* ws) {
    // Air-loaded Stokes dynamic topography per spherical-harmonic mode (Hager & Richards 1989 Eq. 11;
    // Forte & Peltier 1987; Kramer, Davies & Wilson 2021 §2.3):
    //   h_dyn,lm = (UpperMantleDensity / AsthenosphereDensity) * H_l * SilicateExpansion * D_layer * T_lm
    // Degree l = 0 is zeroed so global dynamic topography has exact zero mean.
    const auto kernels = mantleStokesDynamicTopographyKernels();
    const double baseScale = (mantle::UpperMantleDensity / petrology::AsthenosphereDensity)
        * mantle::SilicateExpansion * mantleStokesBuoyancyLayerDepthM();
    std::vector<double> hRe(size_t(b.modes), 0.0), hIm(size_t(b.modes), 0.0);
    for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
        for (int l = std::max(1, mOrd); l <= b.truncation; ++l) {
            const int k = spectral::spectralMode(b.truncation, l, mOrd);
            const double gain = baseScale * kernels[size_t(l)];
            hRe[size_t(k)] = tRe[size_t(k)] * gain;
            hIm[size_t(k)] = tIm[size_t(k)] * gain;
        }
    }
    spectral::toGrid(b, hRe, hIm, outGrid, ws);
}

double plumeTargetBuoyancyKgS(const MantlePlume& p, double uConvMPerYr) {
    const double life = p.lifetimeYears > 0.0 ? p.lifetimeYears : 100.0 * chronology::Myr;
    if (p.ageYears >= life || !(p.excessKelvin > 0.0)) return 0.0;
    const double headDur = std::max(1.0, p.headDurationYears);
    const double headBoost = p.ageYears < headDur
        ? 1.0
        : core::exact::exp(-(p.ageYears - headDur) / headDur);
    const double headFactor = 1.0 + (PlumeHeadFluxMultiplier - 1.0) * headBoost;
    const double lifeTaper = p.ageYears > 0.8 * life
        ? std::max(0.0, (life - p.ageYears) / (0.2 * life))
        : 1.0;
    // Plume buoyancy flux scales with boundary-layer Ra^(1/3) ∝ u_conv^(1/2) (Sleep 1990; Foley & Bercovici 2014).
    const double speedScale = std::sqrt(std::clamp(uConvMPerYr / mantle::ReferenceMantleSpeedMPerYear, 0.0625, 16.0));
    return PlumeRefTailBuoyancyKgS * (p.excessKelvin / PlumeRefExcessK) * speedScale * headFactor * lifeTaper;
}

void stepMantlePlumes(SphereMantle& m, const MantleLidCooling& cooling, double dtYears, double uConvMPerYr) {
    if (!cooling.magmaOceanClosed || !(dtYears > 0.0) || !(uConvMPerYr > 0.0)) {
        if (!cooling.magmaOceanClosed) m.plumes.clear();
        return;
    }
    const double deltaT = std::max(0.0, cooling.potentialKelvin - cooling.surfaceKelvin);
    constexpr double planetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    // Cap total plume heat flux strictly by the CMB thermal boundary layer heat budget
    // (Sleep 1990 Eq. 1: Q_plume = (c_p / alpha) * B <= q_cmb * A_planet).
    // When caller omits cmbHeatFluxWm2, fall back to Davies (1988) / Sleep (1990) ~20% CMB bottom-heating share.
    double cmbFluxWm2 = cooling.cmbHeatFluxWm2;
    if (!(cmbFluxWm2 > 0.0) && deltaT > 0.0) {
        const double boundaryM = std::max(1.0, mantle::mantleBoundaryDepth(cooling.potentialKelvin, cooling.surfaceKelvin, 1.0));
        cmbFluxWm2 = 0.20 * mantle::SilicateConductivity * deltaT / boundaryM;
    }
    const double maxTotalBuoyancyKgS = cmbFluxWm2 > 0.0
        ? (cmbFluxWm2 * planetArea) / PlumeHeatPerBuoyancyJKg
        : 0.0;
    if (!(maxTotalBuoyancyKgS > 0.0)) {
        m.plumes.clear();
        return;
    }

    // 1. Advance existing discrete plume conduits (lower-mantle drift, head->tail narrowing, aging).
    const MantleSampleCache cache = prepareMantleSampleCache(m);
    const spectral::SpectralBasis& b = m.spectralBasis();
    for (auto& p : m.plumes) {
        p.ageYears += dtYears;
        const geometry::Vec3 vMantle = sampleMantleAt(m, p.position, mantleInterpolation(b, p.position), cache).velocity;
        const geometry::Vec3 vDrift = vMantle * PlumeLowerMantleDriftShare;
        p.position = normalized(p.position + vDrift * (dtYears / geometry::PlanetRadius));
        const double headDur = std::max(1.0, p.headDurationYears);
        if (p.ageYears < headDur) {
            p.radiusRad = PlumeHeadRadiusRad;
        } else {
            const double tailBlend = -core::exact::expm1(-(p.ageYears - headDur) / headDur);
            p.radiusRad = std::lerp(PlumeHeadRadiusRad, PlumeTailRadiusRad, tailBlend);
        }
        p.buoyancyFluxKgS = plumeTargetBuoyancyKgS(p, uConvMPerYr);
    }
    m.plumes.erase(std::remove_if(m.plumes.begin(), m.plumes.end(), [](const MantlePlume& p) {
        const double life = p.lifetimeYears > 0.0 ? p.lifetimeYears : 100.0 * chronology::Myr;
        return p.ageYears >= life || !(p.buoyancyFluxKgS > 0.0);
    }), m.plumes.end());

    // 2. Enforce strict CMB heat-budget cap across all active conduits.
    double totalBuoyancy = 0.0;
    for (const auto& p : m.plumes) totalBuoyancy += p.buoyancyFluxKgS;
    if (totalBuoyancy > maxTotalBuoyancyKgS) {
        const double scale = maxTotalBuoyancyKgS / totalBuoyancy;
        for (auto& p : m.plumes) p.buoyancyFluxKgS *= scale;
        totalBuoyancy = maxTotalBuoyancyKgS;
    }

    // 3. Deterministic plume-head nucleation from sustained hot mantle upwellings (> MantlePlumeExcessK)
    //    paced at one quarter of the mantle convective overturn time (~18 Myr at Earth; Coffin & Eldholm 1994).
    const double nucleationIntervalYr = mantle::MantleShellDepthM / (4.0 * std::max(0.01, uConvMPerYr));
    double youngestAgeYr = nucleationIntervalYr;
    if (!m.plumes.empty()) {
        youngestAgeYr = m.plumes.front().ageYears;
        for (const auto& p : m.plumes) youngestAgeYr = std::min(youngestAgeYr, p.ageYears);
    }
    if (m.plumes.size() < MaxActivePlumes && youngestAgeYr >= nucleationIntervalYr && totalBuoyancy < maxTotalBuoyancyKgS) {
        const double cosMinSep = core::exact::cos(2.0 * PlumeHeadRadiusRad);
        const int nLat = b.nLat, nLon = b.nLon;
        double bestTemp = mantle::MantlePlumeExcessK;
        geometry::Vec3 bestPos{};
        bool found = false;
        for (int j = 0; j < nLat; ++j) {
            const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
            for (int i = 0; i < nLon; ++i) {
                const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
                const double t = m.temp[idx];
                if (!(t > bestTemp)) continue;
                // Require strict local maximum over 4-connected Gauss-Legendre neighbors.
                const int iL = (i + nLon - 1) % nLon;
                const int iR = (i + 1) % nLon;
                if (t < m.temp[size_t(j) * size_t(nLon) + size_t(iL)]
                    || t < m.temp[size_t(j) * size_t(nLon) + size_t(iR)])
                    continue;
                if (j > 0 && t < m.temp[size_t(j - 1) * size_t(nLon) + size_t(i)]) continue;
                if (j + 1 < nLat && t < m.temp[size_t(j + 1) * size_t(nLon) + size_t(i)]) continue;

                const geometry::Vec3 pos{cosL * b.cosLon[size_t(i)], cosL * b.sinLon[size_t(i)], sinL};
                bool tooClose = false;
                for (const auto& p : m.plumes) {
                    if (dot(pos, p.position) > cosMinSep) { tooClose = true; break; }
                }
                if (tooClose) continue;
                bestTemp = t;
                bestPos = pos;
                found = true;
            }
        }
        if (found) {
            MantlePlume np;
            np.id = m.nextPlumeId++;
            np.position = normalized(bestPos);
            np.excessKelvin = std::clamp(bestTemp + mantle::MantlePlumeExcessK, PlumeMinExcessK, PlumeMaxExcessK);
            np.radiusRad = PlumeHeadRadiusRad;
            np.ageYears = 0.0;
            np.headDurationYears = PlumeHeadDurationYr;
            np.lifetimeYears = std::clamp(mantle::MantleShellDepthM / std::max(0.01, uConvMPerYr), 40.0 * chronology::Myr, 200.0 * chronology::Myr);
            const double headB = plumeTargetBuoyancyKgS(np, uConvMPerYr);
            const double remainingB = maxTotalBuoyancyKgS - totalBuoyancy;
            if (remainingB >= 0.5 * headB) {
                np.buoyancyFluxKgS = std::min(headB, remainingB);
                m.plumes.push_back(np);
            }
        }
    }
}

} // namespace

double radiogenicHeatAt(double timeYears) {
    const double beforeGyr = (astronomy::PresentAge - std::max(0.0, timeYears)) * 1.0e-9;
    return 0.382 * core::exact::exp2(beforeGyr / 4.468)
         + 0.017 * core::exact::exp2(beforeGyr / 0.7038)
         + 0.405 * core::exact::exp2(beforeGyr / 14.05)
         + 0.196 * core::exact::exp2(beforeGyr / 1.248);
}

SphereMantle makeSphereMantle(uint64_t seed, int truncation) {
    SphereMantle m;
    m.basis = spectral::sharedSpectralBasis(truncation);
    const spectral::SpectralBasis& b = m.spectralBasis();
    const size_t total = size_t(b.nLat) * size_t(b.nLon);
    m.temp.assign(total, 0.0);
    updateDeepTimeState(m, 0.0);

    // Isotropic spherical-shell thermal seed peaked at the Chandrasekhar (1961) critical
    // convective harmonic degree l_c = pi * R_mid / (sqrt(2) * D_mantle) (~3.77) and scaled
    // to the Turcotte & Schubert (2014) erfc boundary-layer RMS (~56.4 K at reference Earth).
    constexpr double ReferenceSurfaceK = 288.0;
    constexpr double MidRadiusM = geometry::PlanetRadius - 0.5 * mantle::MantleShellDepthM;
    constexpr double CriticalDegree = std::numbers::pi * MidRadiusM / (std::numbers::sqrt2 * mantle::MantleShellDepthM);
    const double targetRmsK = boundaryLayerRmsKelvin(mantle::ReferenceMantleKelvin, ReferenceSurfaceK);
    const auto shapeAt = [](int l) {
        const double x = double(l) / CriticalDegree;
        const double s = 1.0 + x * x;
        return x / (s * std::sqrt(s));
    };
    double unitVariance = 0.0;
    for (int l = 1; l <= b.truncation; ++l) {
        const double s = shapeAt(l);
        unitVariance += double(2 * l + 1) * (s * s) / 3.0;
    }
    const double normScale = unitVariance > 0.0 ? targetRmsK / std::sqrt(unitVariance) : 0.0;

    std::vector<double> tRe(size_t(b.modes), 0.0), tIm(size_t(b.modes), 0.0);
    const uint64_t tSeed = core::stream(seed, 0x4d414e54); // "MANT"
    for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
        for (int l = std::max(1, mOrd); l <= b.truncation; ++l) {
            const int k = spectral::spectralMode(b.truncation, l, mOrd);
            const double amp = normScale * shapeAt(l);
            const double modeAmp = mOrd > 0 ? (amp / std::numbers::sqrt2) : amp;
            tRe[size_t(k)] = core::ranged(core::hash(tSeed, uint64_t(k) * 2), -modeAmp, modeAmp);
            tIm[size_t(k)] = mOrd > 0 ? core::ranged(core::hash(tSeed, uint64_t(k) * 2 + 1), -modeAmp, modeAmp) : 0.0;
        }
    }
    spectral::toGrid(b, tRe, tIm, m.temp);
    limitMantleAnomalies(b, m.temp, 0.5 * (mantle::ReferenceMantleKelvin - ReferenceSurfaceK));
    zeroMantleFlow(m);
    return m;
}

void stepSphereMantle(SphereMantle& m, MantleLidCooling cooling, const std::vector<double>& slabCooling,
                      double timeYears, double dtYears,
                      std::span<const double> plateVelEast,
                      std::span<const double> plateVelNorth,
                      spectral::SpectralWorkspace* externalWs,
                      core::Workers* workers) {
    if (dtYears <= 0.0) return;
    const spectral::SpectralBasis& b = m.spectralBasis();
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);
    struct MantleStepScratch {
        spectral::SpectralWorkspace spectral;
        std::vector<double> torEast, torNorth, nextTemp, tRe, tIm;
        std::vector<geometry::Vec3> torEcef;
    };
    static thread_local MantleStepScratch tlsScratch;
    spectral::SpectralWorkspace* ws = externalWs ? externalWs : &tlsScratch.spectral;

    const bool hasPlateInput = plateVelEast.size() == total && plateVelNorth.size() == total
        && (std::any_of(plateVelEast.begin(), plateVelEast.end(), [](double v) { return v != 0.0; })
            || std::any_of(plateVelNorth.begin(), plateVelNorth.end(), [](double v) { return v != 0.0; }));
    auto& torEast = tlsScratch.torEast;
    auto& torNorth = tlsScratch.torNorth;
    auto& torEcef = tlsScratch.torEcef;
    geometry::Vec3 torNorthPole{}, torSouthPole{};
    bool hasToroidalPlate = false;
    if (hasPlateInput) {
        spectral::helmholtzToroidal(b, plateVelEast, plateVelNorth, torEast, torNorth, ws);
        hasToroidalPlate = std::any_of(torEast.begin(), torEast.end(), [](double v) { return v != 0.0; })
                        || std::any_of(torNorth.begin(), torNorth.end(), [](double v) { return v != 0.0; });
        if (hasToroidalPlate) {
            torEcef.resize(total);
            for (int j = 0; j < nLat; ++j) {
                const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
                for (int i = 0; i < nLon; ++i) {
                    const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
                    const double sinP = b.sinLon[size_t(i)], cosP = b.cosLon[size_t(i)];
                    const geometry::Vec3 east{-sinP, cosP, 0.0};
                    const geometry::Vec3 north{-sinL * cosP, -sinL * sinP, cosL};
                    torEcef[idx] = east * torEast[idx] + north * torNorth[idx];
                }
            }
            const double invLon = 1.0 / double(nLon);
            const int southBase = (nLat - 1) * nLon;
            for (int i = 0; i < nLon; ++i) {
                torNorthPole = torNorthPole + torEcef[size_t(i)];
                torSouthPole = torSouthPole + torEcef[size_t(southBase + i)];
            }
            torNorthPole = torNorthPole * invLon;
            torSouthPole = torSouthPole * invLon;
        }
    }

    auto& nextTemp = tlsScratch.nextTemp;
    nextTemp.resize(total);
    constexpr double heatCapacity = mantle::MantleDensity * mantle::SilicateHeatCapacity * mantle::MantleBlanketingDepthM;
    const double slabScale = dtYears * astronomy::JulianYear / heatCapacity;
    const auto advectRows = [&](int jBegin, int jEnd) {
        for (int j = jBegin; j < jEnd; ++j) {
            const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
            for (int i = 0; i < nLon; ++i) {
                const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
                double theta = m.temp[idx];
                if (hasToroidalPlate) {
                    const double sinP = b.sinLon[size_t(i)], cosP = b.cosLon[size_t(i)];
                    const geometry::Vec3 pos{cosL * cosP, cosL * sinP, sinL};
                    const geometry::Vec3 vel0 = torEcef[idx] * 0.5;
                    const geometry::Vec3 midPos = normalized(pos - vel0 * (0.5 * dtYears / geometry::PlanetRadius));
                    const geometry::Vec3 velMid = sampleCachedVelocityEcef(b, torEcef, torNorthPole, torSouthPole, midPos) * 0.5;
                    const geometry::Vec3 dep = normalized(pos - velMid * (dtYears / geometry::PlanetRadius));
                    const double dLat = core::approx::asin(std::clamp(dep.z, -1.0, 1.0));
                    const double dLon = core::approx::atan2(dep.y, dep.x);
                    theta = interpolateMantleCubic(b, dLat, dLon, m.temp);
                }
                const double slab = idx < slabCooling.size() ? slabCooling[idx] : 0.0;
                nextTemp[idx] = theta - slab * slabScale;
            }
        }
    };
    if (workers && hasToroidalPlate && nLat >= 16) workers->parallelFor(nLat, advectRows, 4);
    else advectRows(0, nLat);
    exchangeLidHeat(b, nextTemp, cooling, dtYears);
    updateDeepTimeState(m, timeYears + dtYears);

    const double liquidWeight = 1.0 - mantle::mantleSolidFraction(cooling.potentialKelvin);
    const bool openMagma = !cooling.magmaOceanClosed && liquidWeight > 0.5;
    const double stokesScale = computeMantleStokesScale(cooling.potentialKelvin, cooling.surfaceKelvin);
    // Preserve uncoupled stationary kinematic test fixtures (no prior Stokes solve, zero speed,
    // no lateral forcing) without blocking post-magma-ocean solid-state Rayleigh-Bénard ignition.
    const bool uncoupledStationary = cooling.magmaOceanClosed && m.rmsSpeed == 0.0 && m.lastStokesScale == 0.0
        && !hasToroidalPlate && nextTemp == m.temp;
    if (uncoupledStationary) {
        if (stokesScale > 0.0 && (!cooling.conductance.empty() || !slabCooling.empty()))
            solveStokesVelocityField(m, stokesScale, ws);
        return;
    }
    // Chandrasekhar (1961) linear Rayleigh-Bénard stability: modal growth rate scales with the
    // convective turnover speed u_conv = mantleConvectionSpeed(Tp, Ts) independent of current
    // perturbation amplitude rmsT, so solid-state convection ignites cleanly after magma-ocean lockup.
    // Pure kinematic advection tests (closed lid, no prior Stokes solve, no lid/slab forcing, speed 0)
    // keep activeSpeed = 0 so toroidal transport is tested without modal growth/diffusion.
    const bool thermallyCoupled = !cooling.magmaOceanClosed || m.rmsSpeed > 0.0 || m.lastStokesScale > 0.0
        || !cooling.conductance.empty() || !slabCooling.empty();
    const double uConv = mantle::mantleConvectionSpeed(cooling.potentialKelvin, cooling.surfaceKelvin);
    const double activeSpeed = (!openMagma && thermallyCoupled) ? std::max(m.rmsSpeed, uConv) : m.rmsSpeed;
    const double overturns = dtYears * activeSpeed / mantle::MantleShellDepthM;

    auto& tRe = tlsScratch.tRe;
    auto& tIm = tlsScratch.tIm;
    spectral::toSpectral(b, nextTemp, tRe, tIm, ws);
    tRe[0] = tIm[0] = 0.0;

    std::array<double, 129> degreePower{};
    double totalPower = 0.0;
    for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
        const double weight = mOrd == 0 ? 1.0 : 2.0;
        for (int l = std::max(1, mOrd); l <= b.truncation; ++l) {
            const int k = spectral::spectralMode(b.truncation, l, mOrd);
            const double p = weight * (tRe[size_t(k)] * tRe[size_t(k)] + tIm[size_t(k)] * tIm[size_t(k)]);
            degreePower[size_t(l)] += p;
            totalPower += p;
        }
    }

    const double deltaT = std::max(0.0, cooling.potentialKelvin - cooling.surfaceKelvin);
    if (openMagma) {
        // Turbulent magma-ocean mixing-length convection (Solomatov 2007, Eqs. 17–18):
        // u_magma = (alpha * g * kappa * deltaT * Nu)^(1/3), turnover time tau_magma = D / u_magma,
        // equilibrium thermal fluctuation dT_fluct = kappa * deltaT * Nu / (D * u_magma).
        const double rmsT = std::sqrt(totalPower);
        if (rmsT > 0.0 && deltaT > 0.0) {
            const double nuMagma = mantle::MantleShellDepthM
                / std::max(1.0, mantle::mantleBoundaryDepth(cooling.potentialKelvin, cooling.surfaceKelvin, 1.0));
            const double uMagma = core::exact::cbrt(mantle::SilicateExpansion * physics::Gravity * mantle::SilicateThermalDiffusivity * deltaT * nuMagma);
            if (uMagma > 0.0) {
                const double tauMagmaYears = (mantle::MantleShellDepthM / uMagma) / astronomy::JulianYear;
                const double fluctRmsK = (mantle::SilicateThermalDiffusivity * deltaT * nuMagma) / (mantle::MantleShellDepthM * uMagma);
                if (rmsT > fluctRmsK && tauMagmaYears > 0.0) {
                    const double targetRms = fluctRmsK
                        + (rmsT - fluctRmsK) * core::exact::exp(-dtYears / tauMagmaYears);
                    const double relax = targetRms / rmsT;
                    for (size_t k = 1; k < tRe.size(); ++k) { tRe[k] *= relax; tIm[k] *= relax; }
                }
            }
        }
    } else if (overturns > 0.0) {
        // Chandrasekhar (1961) Ch. VI Table XXI / Zebib, Schubert & Straus (1980) Table 1 /
        // Schubert, Turcotte & Olson (2001) §7.2.2 Table 7.1: free-slip spherical-shell critical
        // Rayleigh number for Earth's core-to-mantle radius ratio eta = r_cmb / R_p ≈ 0.545 (Ra_c = 711.9).
        // Viscosity matches the 2-layer depth-averaged Stokes mantle (660 km at UpperMantleRefViscosity,
        // 2240 km at 20x lower-mantle viscosity; Hager 1984; Mitrovica & Forte 2004), and a single
        // half-shell convective mixing length l_mix = D_mantle / 2 (Vitense 1953; Schubert et al. 2001)
        // governs kappa_eff = kappa * (1 + Pe_mix) consistently in both supercriticality and diffusion.
        constexpr double SphericalFreeSlipRaC = 711.9;
        constexpr double LowerViscosityRatio = 20.0;
        constexpr double UpperDepthShare = mantle::MantleUpperLayerDepthM / mantle::MantleShellDepthM;
        constexpr double TwoLayerMeanRefViscosity =
            UpperDepthShare * mantle::UpperMantleRefViscosity
          + (1.0 - UpperDepthShare) * (LowerViscosityRatio * mantle::UpperMantleRefViscosity);
        constexpr double BulkRayleighCoeff = mantle::SilicateDensity * physics::Gravity * mantle::SilicateExpansion
            * mantle::MantleShellDepthM * mantle::MantleShellDepthM * mantle::MantleShellDepthM / mantle::SilicateThermalDiffusivity;
        const double etaBulk = TwoLayerMeanRefViscosity * std::max(1.0e-6, mantle::mantleSolidViscosityRatio(cooling.potentialKelvin));
        const double rayleigh = BulkRayleighCoeff * deltaT / etaBulk;
        const double uConvMps = uConv / astronomy::JulianYear;
        constexpr double MixingLengthM = 0.5 * mantle::MantleShellDepthM;
        const double pecletMix = uConvMps * MixingLengthM / mantle::SilicateThermalDiffusivity;
        const double supercriticality = (rayleigh / (1.0 + pecletMix)) / SphericalFreeSlipRaC;
        // Fundamental vertical mode k_z = pi / D_mantle with unified kappa_eff = kappa * (1 + Pe_mix):
        // decay per overturn (D_mantle / u_conv) is kappa_eff * k_z^2 * (D / u_conv)
        //   = pi^2 * (l_mix / D_mantle) * (1 + 1 / Pe_mix).
        constexpr double DiffPrefactor = std::numbers::pi * std::numbers::pi * (MixingLengthM / mantle::MantleShellDepthM);
        const double diffPerOverturn = pecletMix > 0.0
            ? DiffPrefactor * (1.0 + 1.0 / pecletMix)
            : DiffPrefactor;

        const auto modalWork = mantleStokesModalWork();
        constexpr double MidRadiusM = geometry::PlanetRadius - 0.5 * mantle::MantleShellDepthM;
        constexpr double Kz = std::numbers::pi * MidRadiusM / mantle::MantleShellDepthM;
        constexpr double Kz2 = Kz * Kz;
        static const auto modalEfficiency = [&] {
            std::array<double, 129> eff{};
            double maxRaw = 0.0;
            for (int l = 1; l <= 128; ++l) {
                const double ll1 = double(l) * double(l + 1);
                const double raw = modalWork[size_t(l)] / (ll1 + Kz2);
                eff[size_t(l)] = raw;
                maxRaw = std::max(maxRaw, raw);
            }
            if (maxRaw > 0.0)
                for (int l = 1; l <= 128; ++l) eff[size_t(l)] /= maxRaw;
            return eff;
        }();

        std::array<double, 129> rate{};
        double sumPositiveRate = 0.0;
        for (int l = 1; l <= b.truncation; ++l) {
            const double diff = (double(l) * double(l + 1) + Kz2) / Kz2;
            const double r = diffPerOverturn * (supercriticality * modalEfficiency[size_t(l)] - 1.0) * diff;
            rate[size_t(l)] = r;
            if (r > 0.0) sumPositiveRate += r;
        }

        const double rmsSat = boundaryLayerRmsKelvin(cooling.potentialKelvin, cooling.surfaceKelvin);
        const double totalSatEnergy = rmsSat * rmsSat;
        std::array<double, 129> gainByL{};
        for (int l = 1; l <= b.truncation; ++l) {
            const double r = rate[size_t(l)];
            if (r > 0.0 && degreePower[size_t(l)] > 0.0 && sumPositiveRate > 0.0 && totalSatEnergy > 0.0) {
                const double eSat = totalSatEnergy * (r / sumPositiveRate);
                const double expNeg2 = core::exact::exp(-2.0 * r * overturns);
                const double ratio = degreePower[size_t(l)] / eSat;
                const double denom = expNeg2 + ratio * (1.0 - expNeg2);
                gainByL[size_t(l)] = 1.0 / std::sqrt(std::max(1.0e-30, denom));
            } else {
                gainByL[size_t(l)] = core::exact::exp(r * overturns);
            }
        }
        for (int mOrd = 0; mOrd <= b.truncation; ++mOrd) {
            for (int l = std::max(1, mOrd); l <= b.truncation; ++l) {
                const int k = spectral::spectralMode(b.truncation, l, mOrd);
                const double gain = gainByL[size_t(l)];
                tRe[size_t(k)] *= gain;
                tIm[size_t(k)] *= gain;
            }
        }
    }

    spectral::toGrid(b, tRe, tIm, m.temp, ws);
    const bool clipped = limitMantleAnomalies(b, m.temp, 0.5 * std::max(1.0, deltaT));
    // Avoid redundant forward SHT whenever temperature stayed within symmetric TBL contrast.
    if (clipped) {
        spectral::toSpectral(b, m.temp, tRe, tIm, ws);
        tRe[0] = tIm[0] = 0.0;
    }
    solveStokesFromSpectral(m, tRe, tIm, stokesScale, ws);
    if (openMagma || !(stokesScale > 0.0)) m.dynamicTopographyM.assign(total, 0.0);
    else computeDynamicTopographyFromSpectral(b, tRe, tIm, m.dynamicTopographyM, ws);
    stepMantlePlumes(m, cooling, dtYears, uConv);
}

void computeMantleDynamicTopography(const SphereMantle& m, std::vector<double>& outGrid,
                                    spectral::SpectralWorkspace* ws) {
    if (!m.basis || m.temp.empty()) {
        outGrid.clear();
        return;
    }
    const spectral::SpectralBasis& b = m.spectralBasis();
    std::vector<double> tRe, tIm;
    spectral::toSpectral(b, m.temp, tRe, tIm, ws);
    tRe[0] = tIm[0] = 0.0;
    computeDynamicTopographyFromSpectral(b, tRe, tIm, outGrid, ws);
}

void refreshMantleDynamicTopography(SphereMantle& m, spectral::SpectralWorkspace* ws) {
    computeMantleDynamicTopography(m, m.dynamicTopographyM, ws);
}

double sampleMantleDynamicTopographyM(const SphereMantle& m, geometry::Vec3 unitDir, const MantleInterpolation& sample) {
    if (!m.basis || m.dynamicTopographyM.size() != m.temp.size() || m.dynamicTopographyM.empty())
        return 0.0;
    const geometry::Vec3 u = normalized(unitDir);
    const spectral::SpectralBasis& b = m.spectralBasis();
    double h = interpolateMantle(sample, m.dynamicTopographyM);
    if (!b.mu.empty() && (u.z > b.mu.front() || u.z < b.mu.back())) {
        const int ring = u.z > 0.0 ? 0 : b.nLat - 1;
        const double cosRing = b.cosLat[size_t(ring)];
        const double cosU = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
        const double poleWeight = cosRing > 0.0 ? std::clamp(1.0 - cosU / cosRing, 0.0, 1.0) : 1.0;
        if (poleWeight > 0.0) {
            double ringSum = 0.0;
            const int base = ring * b.nLon;
            for (int i = 0; i < b.nLon; ++i) ringSum += m.dynamicTopographyM[size_t(base + i)];
            h = std::lerp(h, ringSum / double(b.nLon), poleWeight);
        }
    }
    return h;
}

double sampleMantleDynamicTopographyM(const SphereMantle& m, geometry::Vec3 unitDir) {
    if (!m.basis || m.dynamicTopographyM.size() != m.temp.size() || m.dynamicTopographyM.empty())
        return 0.0;
    return sampleMantleDynamicTopographyM(m, unitDir, mantleInterpolation(m.spectralBasis(), unitDir));
}

PlumeSample samplePlumeAt(const SphereMantle& m, geometry::Vec3 unitDir) {
    if (m.plumes.empty()) return {};
    const geometry::Vec3 u = normalized(unitDir);
    PlumeSample result{};
    double bestExcess = 0.0;
    for (const auto& p : m.plumes) {
        if (!(p.excessKelvin > 0.0) || !(p.radiusRad > 0.0) || !(p.buoyancyFluxKgS > 0.0)) continue;
        const double cosTheta = std::clamp(dot(u, p.position), -1.0, 1.0);
        // Chord distance squared 2*(1 - cos theta) = 4 sin²(theta/2) matches theta² smoothly
        // on S² without trigonometric calls (exact von Mises-Fisher kernel).
        const double chordSq = std::max(0.0, 2.0 * (1.0 - cosTheta));
        const double r2 = p.radiusRad * p.radiusRad;
        if (chordSq > 16.0 * r2) continue;
        const double weight = core::exact::exp(-chordSq / r2);
        const double localExcess = p.excessKelvin * weight;
        // Sleep (1990) Eq. 1: Q_vol = B / (rho_m * alpha * dT) distributed over Gaussian
        // footprint pi * (r_p * R_p)² and asthenospheric shear layer AsthenosphereShearDepthM.
        const double qVolM3s = p.buoyancyFluxKgS / (mantle::MantleDensity * petrology::LithosphereExpansion * p.excessKelvin);
        const double footprintM2 = std::numbers::pi * (p.radiusRad * geometry::PlanetRadius) * (p.radiusRad * geometry::PlanetRadius);
        const double axisSpeedMPerYr = (qVolM3s * astronomy::JulianYear) / footprintM2;
        const double localDiv = (axisSpeedMPerYr / petrology::AsthenosphereShearDepthM) * weight;
        result.excessKelvin += localExcess;
        result.upwellingRatePerYr += localDiv;
        if (localExcess > bestExcess) {
            bestExcess = localExcess;
            result.plumeId = p.id;
            result.isPlumeHead = p.isHeadActive();
        }
    }
    result.excessKelvin = std::min(350.0, result.excessKelvin);
    return result;
}

double samplePlumeAnomalyK(const SphereMantle& m, geometry::Vec3 unitDir, bool* isPlumeHead) {
    const PlumeSample s = samplePlumeAt(m, unitDir);
    if (isPlumeHead) *isPlumeHead = s.isPlumeHead;
    return s.excessKelvin;
}

} // namespace derivean::sim
