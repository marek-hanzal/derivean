#include "astronomy/fn/DeepTime.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/Orbit.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::astronomy {
namespace {

constexpr double Deg = std::numbers::pi / 180.0;
constexpr double TwoPi = 2.0 * std::numbers::pi;
constexpr double ArcsecToRad = std::numbers::pi / (180.0 * 3600.0);
constexpr double Lat65NRad = 65.0 * Deg;
constexpr double SolarConstantRefWm2 = 1361.0;

// Dominant secular eccentricity eigenmodes (g_j in arcsec/yr, Berger 1978 Table 1;
// Laskar et al. 2004 Table 6). Pairwise beats yield the 405.1 kyr (g2-g5) and ~95-131 kyr
// (g3-g5, g4-g5, g3-g2, g4-g2) eccentricity cycles.
struct EccMode {
    double amp;
    double freqArcsecYr;
    double phaseRad;
};

constexpr std::array<EccMode, 5> EccModes{{
    {0.018986,  4.2575, 0.5349}, // g5 (Jupiter)
    {0.016354,  7.4567, 3.4437}, // g2 (Venus)  -> g2 - g5 = 405.1 kyr
    {0.014756, 17.9155, 5.3940}, // g4 (Mars)   -> g4 - g5 =  94.9 kyr, g4 - g2 = 123.9 kyr
    {0.010282, 17.3647, 5.2916}, // g3 (Earth)  -> g3 - g5 =  98.9 kyr, g3 - g2 = 130.8 kyr
    {0.004285,  5.5964, 1.4840}, // g1 (Mercury)
}};

// Dominant obliquity precession-inclination modes (Berger 1978 Table 2; Laskar et al. 2004 Table 7).
// Mean obliquity 23.320556 deg, led by the 41.00 kyr (31.60997"/yr) cycle.
struct OblMode {
    double ampArcsec;
    double freqArcsecYr;
    double phaseRad;
};

constexpr double MeanObliquityRad = 23.320556 * Deg;
constexpr double GeneralPrecessionArcsecYr = 50.4758; // p -> p + g_j gives 19.0, 19.1, 22.4, 23.7 kyr

constexpr std::array<OblMode, 5> OblModes{{
    {2462.22, 31.60997, 4.3982}, // 41.00 kyr
    { 857.32, 32.62050, 4.9183}, // 39.73 kyr
    { 629.32, 24.17220, 2.2400}, // 53.62 kyr
    { 414.28, 31.98378, 5.1091}, // 40.52 kyr
    { 311.76, 44.82834, 2.6810}, // 28.91 kyr
}};

double sincHalf(double omegaRadYr, double windowYears) {
    if (!(windowYears > 0.0)) return 1.0;
    const double x = 0.5 * omegaRadYr * windowYears;
    if (std::abs(x) < 1.0e-8) return 1.0 - (x * x) / 6.0;
    return core::exact::sin(x) / x;
}

double seedPhaseOffset(uint64_t seed, uint64_t salt) {
    if (seed == 0) return 0.0;
    return TwoPi * core::unit(core::hash(core::stream(seed, 0x4D494C4BULL), salt));
}

double wrapTwoPi(double rad) {
    double r = std::fmod(rad, TwoPi);
    return r < 0.0 ? r + TwoPi : r;
}

// Secular mean reference insolation at 65°N summer solstice (e = e_rms, obliquity = mean, e sin varpi = 0).
double baselineInsolation65NWm2() {
    double e2Mean = 0.0;
    for (const auto& m : EccModes) e2Mean += m.amp * m.amp;
    return summerSolsticeInsolationWm2(Lat65NRad, MeanObliquityRad, std::sqrt(e2Mean), 0.0, SolarConstantRefWm2);
}

} // namespace

MilankovitchState milankovitchAveraged(uint64_t seed, double midTimeYears, double windowYears) {
    const double t = std::isfinite(midTimeYears) ? midTimeYears : 0.0;
    const double w = (std::isfinite(windowYears) && windowYears > 0.0) ? windowYears : 0.0;
    const double pRadYr = GeneralPrecessionArcsecYr * ArcsecToRad;
    const double psi0 = seedPhaseOffset(seed, 100);

    std::array<double, EccModes.size()> eccPhase{};
    for (size_t i = 0; i < EccModes.size(); ++i) {
        const double gi = EccModes[i].freqArcsecYr * ArcsecToRad;
        eccPhase[i] = gi * t + EccModes[i].phaseRad + seedPhaseOffset(seed, i + 1);
    }

    // Window-averaged e^2 via exact pairwise beat identity:
    //   e^2(t) = sum M_i^2 + 2 sum_{i<j} M_i M_j cos((g_i - g_j) t + beta_i - beta_j).
    // Preserves RMS eccentricity under coarse multi-Myr averaging while resolving 95-131 & 405 kyr cycles.
    double e2Avg = 0.0;
    for (size_t i = 0; i < EccModes.size(); ++i) {
        e2Avg += EccModes[i].amp * EccModes[i].amp;
        for (size_t j = i + 1; j < EccModes.size(); ++j) {
            const double dOmega = (EccModes[i].freqArcsecYr - EccModes[j].freqArcsecYr) * ArcsecToRad;
            e2Avg += 2.0 * EccModes[i].amp * EccModes[j].amp * sincHalf(dOmega, w)
                   * core::exact::cos(eccPhase[i] - eccPhase[j]);
        }
    }
    const double ecc = std::clamp(std::sqrt(std::max(0.0, e2Avg)), 0.0, 0.12);

    // Climatic precession e*sin(varpi) and e*cos(varpi) at 19-23 kyr frequencies (p + g_j).
    double eSinVarpi = 0.0;
    double eCosVarpi = 0.0;
    for (size_t i = 0; i < EccModes.size(); ++i) {
        const double omega = pRadYr + EccModes[i].freqArcsecYr * ArcsecToRad;
        const double atten = sincHalf(omega, w);
        const double phi = omega * t + EccModes[i].phaseRad + seedPhaseOffset(seed, i + 1) + psi0;
        eSinVarpi += EccModes[i].amp * atten * core::exact::sin(phi);
        eCosVarpi += EccModes[i].amp * atten * core::exact::cos(phi);
    }
    const double varpi = (eSinVarpi != 0.0 || eCosVarpi != 0.0)
        ? wrapTwoPi(core::exact::atan2(eSinVarpi, eCosVarpi))
        : 0.0;

    // Obliquity epsilon(t) around 23.32 deg with 41 kyr dominant harmonic.
    double obl = MeanObliquityRad;
    for (size_t i = 0; i < OblModes.size(); ++i) {
        const double omega = OblModes[i].freqArcsecYr * ArcsecToRad;
        const double phi = omega * t + OblModes[i].phaseRad + seedPhaseOffset(seed, 50 + i);
        obl += (OblModes[i].ampArcsec * ArcsecToRad) * sincHalf(omega, w) * core::exact::cos(phi);
    }
    obl = std::clamp(obl, 18.0 * Deg, 30.0 * Deg);

    // 65°N summer-solstice daily insolation anomaly (Berger 1978, Eqs. 1-6).
    const double oneMinusE2 = std::max(0.5, 1.0 - ecc * ecc);
    const double invR = (1.0 + eSinVarpi) / oneMinusE2;
    const double sinPhi = core::exact::sin(Lat65NRad);
    const double cosPhi = core::exact::cos(Lat65NRad);
    const double sinEps = core::exact::sin(obl);
    const double cosEps = core::exact::cos(obl);
    const double cosH0 = std::clamp(-(sinPhi * sinEps) / std::max(1.0e-12, cosPhi * cosEps), -1.0, 1.0);
    const double h0 = core::exact::acos(cosH0);
    const double sinH0 = std::sqrt(std::max(0.0, 1.0 - cosH0 * cosH0));
    const double insol65N = (SolarConstantRefWm2 / std::numbers::pi) * (invR * invR)
                          * (h0 * sinPhi * sinEps + cosPhi * cosEps * sinH0);
    static const double base65N = baselineInsolation65NWm2();
    const double anom65N = insol65N - base65N;

    // Effective orbital climate forcing multiplier: exact Keplerian annual-mean (1 - e^2)^(-1/2)
    // modulated by high-latitude summer insolation and eccentricity pacing (~+/-2.5% cryospheric swing).
    static const double eRms = [] {
        double s = 0.0;
        for (const auto& m : EccModes) s += m.amp * m.amp;
        return std::sqrt(s);
    }();
    const double eccMeanGain = 1.0 / std::sqrt(oneMinusE2);
    const double insolShare = anom65N / 50.0;
    const double eccShare = (ecc - eRms) / 0.030;
    const double forcing = std::clamp(eccMeanGain * (1.0 + 0.012 * insolShare + 0.008 * eccShare), 0.96, 1.04);

    return {ecc, obl, varpi, anom65N, forcing};
}

MilankovitchState milankovitchAt(uint64_t seed, double timeYears) {
    return milankovitchAveraged(seed, timeYears, 0.0);
}

} // namespace derivean::astronomy
