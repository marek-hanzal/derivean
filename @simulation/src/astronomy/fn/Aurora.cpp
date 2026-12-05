#include "astronomy/fn/Aurora.hpp"
#include "core/fn/Exact.hpp"

#include "astronomy/constant/Sky.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::astronomy {
namespace {

constexpr double Deg = std::numbers::pi / 180.0;
constexpr double TwoPi = 2.0 * std::numbers::pi;
constexpr double SchwabeCycleDays = 11.0 * 365.25;
constexpr double CarringtonRotationDays = 27.2753;
// Mean quiet-to-moderate Newell coupling reference from Newell et al. (2007/2009) Table 1.
constexpr double NewellReference = 4421.0;

uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

double unitRand(uint64_t key) {
    return double(mix64(key) >> 11) * (1.0 / 9007199254740992.0);
}

// Smooth value noise in [0, 1] along 1D time coordinate `t`.
double smoothNoise(uint64_t salt, double t) {
    const int64_t i0 = int64_t(std::floor(t));
    const double f = t - double(i0);
    const double u = f * f * (3.0 - 2.0 * f);
    const double a = unitRand(salt ^ (uint64_t(i0) * 0x9E3779B97F4A7C15ULL));
    const double b = unitRand(salt ^ (uint64_t(i0 + 1) * 0x9E3779B97F4A7C15ULL));
    return a + (b - a) * u;
}

double smoothstep(double edge0, double edge1, double x) {
    const double t = std::clamp((x - edge0) / (edge1 - edge0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

} // namespace

AuroraState auroraAt(uint64_t seed, const Instant& instant, const Sky& sky, geometry::Vec3 observerEcef,
                     double magneticFieldMicroT, int magneticPolarity, double reversalFactor) {
    AuroraState st;
    const uint64_t magSeed = mix64(seed ^ 0xA0505A17C0FFEE42ULL);

    // 1. Planet's tilted magnetic dipole axis (8°..14° tilt from geographic pole, flipped when reversed).
    const double tiltRad = (8.5 + 5.0 * unitRand(magSeed + 1)) * Deg;
    const double lonRad = TwoPi * unitRand(magSeed + 2);
    const double polaritySign = magneticPolarity < 0 ? -1.0 : 1.0;
    st.dipoleNorthEcef = geometry::normalized({
        core::exact::sin(tiltRad) * core::exact::cos(lonRad),
        core::exact::sin(tiltRad) * core::exact::sin(lonRad),
        core::exact::cos(tiltRad),
    }) * polaritySign;

    // 2. Deterministic solar activity: 11-yr Schwabe cycle + 27.27-day Carrington coronal-hole streams
    //    + rare CME geomagnetic storms (heavy-tailed Poisson arrivals over 3-day slots).
    const double jd = instant.epoch + instant.seconds / JulianDay;
    const double cyclePhase = TwoPi * (jd - J2000) / SchwabeCycleDays + TwoPi * unitRand(magSeed + 3);
    const double solarCycle = 0.5 + 0.5 * core::exact::sin(cyclePhase); // 0 = solar min, 1 = solar max

    // Coronal-hole high-speed stream (HSS): recurrent every ~27.28 days.
    const double rotPhase = (jd - J2000) / CarringtonRotationDays + unitRand(magSeed + 4);
    const double hssWave = smoothNoise(magSeed ^ 0x1111ULL, rotPhase * 2.0);
    const double hssBoost = core::exact::pow(hssWave, 2.2) * (160.0 + 120.0 * solarCycle);

    // Rare CME storm slots (every 3.0 days, checked across [slot - 1, slot + 1] for smooth onset & 36 h recovery).
    constexpr double SlotDays = 3.0;
    const int64_t slot = int64_t(std::floor((jd - J2000) / SlotDays));
    double cmeSpeed = 0.0;
    double cmeBt = 0.0;
    double cmeSouth = 0.0;
    for (int64_t s = slot - 1; s <= slot + 1; ++s) {
        const uint64_t sk = mix64(magSeed ^ (uint64_t(s) * 0xBF58476D1CE4E5B9ULL));
        const double uProb = unitRand(sk + 1);
        // Storm occurrence rises with Schwabe cycle: ~14% chance per 3-day slot near solar max, ~5% at min.
        const double stormChance = 0.05 + 0.10 * solarCycle;
        if (uProb > stormChance) continue;

        const double tPeak = J2000 + (double(s) + 0.15 + 0.70 * unitRand(sk + 2)) * SlotDays;
        const double dtDays = jd - tPeak;
        if (dtDays < -0.35 || dtDays > 2.2) continue;

        // Fast shock arrival (~4 h rise) and exponential Dst recovery (~18 h decay).
        const double env = dtDays < 0.0
            ? core::exact::exp(-core::exact::pow(dtDays / 0.14, 2.0))
            : core::exact::exp(-dtDays / 0.72);
        // Heavy-tailed intensity: mostly G1-G2 moderate storms, rare G4-G5 superstorms (~1-2 per solar cycle).
        const double tail = -core::exact::log(std::max(1e-4, unitRand(sk + 3)));
        const double sev = std::min(1.0, tail * 0.22 * (0.75 + 0.45 * solarCycle));

        cmeSpeed = std::max(cmeSpeed, env * (200.0 + 680.0 * sev));
        cmeBt = std::max(cmeBt, env * (6.0 + 28.0 * sev));
        cmeSouth = std::max(cmeSouth, env * (0.55 + 0.45 * sev));
    }

    // Substorm-scale IMF fluctuations (hours scale) so auroral curtains wax and wane naturally through the night.
    const double subHour = smoothNoise(magSeed ^ 0x3333ULL, (jd - J2000) * 6.0);
    st.solarWindKmS = std::clamp(340.0 + 55.0 * solarCycle + hssBoost + cmeSpeed, 300.0, 1250.0);
    st.imfBtNt = std::clamp(3.8 + 2.5 * solarCycle + 4.5 * hssWave + cmeBt, 1.5, 45.0);
    // Clock angle theta_c in [0, pi]: pi = purely southward B_z < 0 (maximum magnetospheric reconnection).
    const double baseSouth = 0.32 + 0.48 * subHour + 0.18 * hssWave;
    const double southShare = std::clamp(std::max(baseSouth, cmeSouth), 0.05, 1.0);
    st.clockAngleRad = southShare * std::numbers::pi;

    // 3. Newell et al. (2007, 2009) magnetospheric coupling function (NOAA OVATION Prime driver):
    //    dPhi_MP/dt = v_sw^(4/3) * B_T^(2/3) * sin^(8/3)(theta_c / 2)
    const double sinHalf = core::exact::sin(st.clockAngleRad * 0.5);
    st.newellCoupling = core::exact::pow(st.solarWindKmS, 4.0 / 3.0)
                        * core::exact::pow(st.imfBtNt, 2.0 / 3.0)
                        * core::exact::pow(std::max(0.0, sinHalf), 8.0 / 3.0);

    const double activity = st.newellCoupling / NewellReference;
    st.kp = std::clamp(0.7 + 2.35 * core::exact::log2(1.0 + activity), 0.0, 9.0);

    // OVATION Prime empirical oval geometry (midnight sector) coupled to live planetary dipole:
    // Polar-cap colatitude scales as B^(-1/6) (Siscoe & Chen 1975; Newell et al. 2009), widening and
    // shifting equatorward with enhanced precipitation during low-dipole reversal windows, and fading
    // smoothly to zero when the core dynamo dies completely (B -> 0).
    constexpr double ReferenceDipoleMicroT = 30.0;
    const double bMicroT = std::max(0.0, magneticFieldMicroT);
    const double rev = std::clamp(reversalFactor, 0.0, 1.0);
    const double dynamoMask = smoothstep(0.1, 1.5, bMicroT);
    const double baseLatDeg = std::clamp(70.5 - 2.32 * st.kp, 46.0, 74.0);
    const double baseColatDeg = 90.0 - baseLatDeg;
    const double bScale = core::exact::pow(std::max(bMicroT, 0.5) / ReferenceDipoleMicroT, -1.0 / 6.0);
    const double scaledColatDeg = baseColatDeg * bScale * (1.0 + 0.12 * rev);
    const double ovalLatDeg = std::clamp(90.0 - scaledColatDeg, 20.0, 82.0);
    const double widthScale = bScale * (1.0 + 0.45 * rev);
    const double precBoost = 1.0 + 0.35 * rev + 0.25 * std::max(0.0, bScale - 1.0);

    st.ovalLatRad = dynamoMask > 0.0 ? ovalLatDeg * Deg : 0.0;
    st.ovalWidthRad = dynamoMask > 0.0 ? std::clamp((2.8 + 0.62 * st.kp) * widthScale, 2.0, 22.0) * Deg : 0.0;
    const double baseIntensity = std::clamp(0.18 + 0.72 * core::exact::pow(activity, 0.78), 0.12, 3.6);
    st.intensity = dynamoMask > 0.0 ? std::clamp(baseIntensity * precBoost, 0.0, 4.5) * dynamoMask : 0.0;
    st.electronEnergyKeV = dynamoMask > 0.0 ? std::clamp(1.2 + 0.95 * st.kp, 1.0, 12.0) * dynamoMask : 0.0;

    // 4. Deep-time atmospheric composition from planet's age (yr since formation):
    //    - Hadean / Archean (< 2.3 Ga): anoxic N2/CO2 atmosphere -> trace O, dominant N2 blue-violet aurora!
    //    - Great Oxidation Event (~2.4 Ga) & Neoproterozoic (~3.9 Ga = 0.7 Ga ago): O2 rises -> emerald green & crimson!
    const double ageGa = instant.age * 1e-9;
    const double goe = smoothstep(2.15, 2.65, ageGa);
    const double neo = smoothstep(3.60, 4.10, ageGa);
    st.oxygenShare = std::clamp(0.05 + 0.55 * goe + 0.40 * neo, 0.05, 1.0);
    st.nitrogenShare = std::clamp(1.0 - 0.52 * st.oxygenShare, 0.35, 1.0);

    // 5. Evaluate local overhead auroral intensity at observer's geomagnetic latitude & magnetic local time (MLT).
    const geometry::Vec3 obsUnit = normalized(observerEcef);
    const double magLat = core::exact::asin(std::clamp(dot(obsUnit, st.dipoleNorthEcef), -1.0, 1.0));
    const geometry::Vec3 sunUnit = normalized(sky.sun);
    const geometry::Vec3 noonDir = normalized(sunUnit - st.dipoleNorthEcef * dot(sunUnit, st.dipoleNorthEcef));
    const geometry::Vec3 obsHoriz = obsUnit - st.dipoleNorthEcef * dot(obsUnit, st.dipoleNorthEcef);
    const double obsHorizLen = length(obsHoriz);
    const double midnight = obsHorizLen > 1e-4 ? -dot(obsHoriz * (1.0 / obsHorizLen), noonDir) : 0.0;
    const double targetLat = st.ovalLatRad - 3.5 * Deg * midnight;
    const double dLat = (std::abs(magLat) - targetLat) / std::max(st.ovalWidthRad, 0.02);
    const double mltGain = 0.40 + 0.95 * std::clamp(midnight * 0.5 + 0.5, 0.0, 1.0);
    st.localIntensity = st.intensity > 0.0 ? st.intensity * mltGain * core::exact::exp(-dLat * dLat) : 0.0;

    return st;
}

} // namespace derivean::astronomy
