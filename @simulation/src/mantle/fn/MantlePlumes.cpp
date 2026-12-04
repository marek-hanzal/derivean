#include "mantle/fn/MantleInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "chronology/constant/Timeline.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::mantle {
namespace {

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
constexpr double PlumeHeatPerBuoyancyJKg = petrology::SilicateHeatCapacity / petrology::LithosphereExpansion; // c_p / alpha (Sleep 1990 Eq. 1)
constexpr size_t MaxActivePlumes = 16;                // primary deep lower-mantle plumes (Courtillot et al. 2003)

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
    const double speedScale = std::sqrt(std::clamp(uConvMPerYr / ReferenceMantleSpeedMPerYear, 0.0625, 16.0));
    return PlumeRefTailBuoyancyKgS * (p.excessKelvin / PlumeRefExcessK) * speedScale * headFactor * lifeTaper;
}

} // namespace

void stepMantlePlumes(MantleState& m, const MantleLidCooling& cooling, double dtYears, double uConvMPerYr) {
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
        const double boundaryM = std::max(1.0, mantleBoundaryDepth(cooling.potentialKelvin, cooling.surfaceKelvin, 1.0));
        cmbFluxWm2 = 0.20 * petrology::SilicateConductivity * deltaT / boundaryM;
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
    const double nucleationIntervalYr = MantleShellDepthM / (4.0 * std::max(0.01, uConvMPerYr));
    double youngestAgeYr = nucleationIntervalYr;
    if (!m.plumes.empty()) {
        youngestAgeYr = m.plumes.front().ageYears;
        for (const auto& p : m.plumes) youngestAgeYr = std::min(youngestAgeYr, p.ageYears);
    }
    if (m.plumes.size() < MaxActivePlumes && youngestAgeYr >= nucleationIntervalYr && totalBuoyancy < maxTotalBuoyancyKgS) {
        const double cosMinSep = core::exact::cos(2.0 * PlumeHeadRadiusRad);
        const int nLat = b.nLat, nLon = b.nLon;
        double bestTemp = MantlePlumeExcessK;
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
            np.excessKelvin = std::clamp(bestTemp + MantlePlumeExcessK, PlumeMinExcessK, PlumeMaxExcessK);
            np.radiusRad = PlumeHeadRadiusRad;
            np.ageYears = 0.0;
            np.headDurationYears = PlumeHeadDurationYr;
            np.lifetimeYears = std::clamp(MantleShellDepthM / std::max(0.01, uConvMPerYr), 40.0 * chronology::Myr, 200.0 * chronology::Myr);
            const double headB = plumeTargetBuoyancyKgS(np, uConvMPerYr);
            const double remainingB = maxTotalBuoyancyKgS - totalBuoyancy;
            if (remainingB >= 0.5 * headB) {
                np.buoyancyFluxKgS = std::min(headB, remainingB);
                m.plumes.push_back(np);
            }
        }
    }
}

PlumeSample samplePlumeAt(const MantleState& m, geometry::Vec3 unitDir) {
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
        // Because DecompressionMelting integrates linear shear taper (z - z_lid)/h_a over [0, h_a]
        // (area = h_a / 2), exact volume-flux continuity requires localDiv = (2 * w / h_a) * weight.
        const double qVolM3s = p.buoyancyFluxKgS / (petrology::MantleDensity * petrology::LithosphereExpansion * p.excessKelvin);
        const double footprintM2 = std::numbers::pi * (p.radiusRad * geometry::PlanetRadius) * (p.radiusRad * geometry::PlanetRadius);
        const double axisSpeedMPerYr = (qVolM3s * astronomy::JulianYear) / footprintM2;
        const double localDiv = (2.0 * axisSpeedMPerYr / petrology::AsthenosphereShearDepthM) * weight;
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

double samplePlumeAnomalyK(const MantleState& m, geometry::Vec3 unitDir, bool* isPlumeHead) {
    const PlumeSample s = samplePlumeAt(m, unitDir);
    if (isPlumeHead) *isPlumeHead = s.isPlumeHead;
    return s.excessKelvin;
}

} // namespace derivean::mantle
