#include "hydrology/fn/RiversInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "hydrology/constant/Fluvial.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::hydrology {
namespace detail {
namespace {

constexpr double CratonGraniteTensileMpa = 10.0;
constexpr double CratonShieldTensileMpa = 12.0; // Sklar & Dietrich (2001) intact shield crystalline granite/gneiss
constexpr double OrogenMetamorphicTensileMpa = 9.5;
constexpr double YoungFelsicTensileMpa = 9.0;   // fractured young/mobile non-cratonic felsic rock
constexpr double ArcVolcanicTensileMpa = 8.5;

// Whipple & Tucker (1999) / Howard (1994) / Stock & Montgomery (1999, Table 2) stream-power
// bedrock incision law E = K * A^m * S^n (m = 0.45, n = 1.0, K_basalt = 0.70e-6 m^(0.1)/yr,
// ice-free mean continental runoff r_bar = 0.30 m/yr, Trenberth et al. 2007; credits/landscape.md).
constexpr double StreamPowerAreaExp = 0.45;
constexpr double StockMontgomeryBasaltK = 0.70e-6; // m^(1 - 2m)/yr at m = 0.45, n = 1
constexpr double MeanContinentalRunoffMYr = 0.30; // Trenberth et al. (2007) Fig. 1 ice-free land runoff

} // namespace

// Leopold & Maddock (1953) hydraulic channel width W_c = 4 * sqrt(Q_s) (m).
// Keeps unit discharge q_ch = Q / W_c and channel bed area W_c * reach strictly
// mesh-independent across L4/L5/L6/L7 (credits/landscape.md).
double riverChannelWidthM(double dischargeM3Yr, double maxWidthM) {
    if (!(dischargeM3Yr > 0.0)) return 0.0;
    const double width = FluvialChannelWidthCoeff * std::sqrt(dischargeM3Yr / astronomy::JulianYear);
    return maxWidthM > 0.0 ? std::min(width, maxWidthM) : width;
}

// Ferguson & Church (2004) Eq. 4 & Table 2 universal grain settling velocity (m/s)
// for natural mineral grains (C_1 = 18, C_2 = 1.0, water kinematic viscosity nu = 1.004e-6 m²/s
// at 20 °C; credits/coasts.md, credits/landscape.md). Uses IEEE-754 exact std::sqrt only.
double fergusonChurchSettlingMs(double grainDiameterM, double grainDensityKgM3, double fluidDensityKgM3) {
    constexpr double C1 = 18.0;
    constexpr double C2 = 1.0;
    constexpr double WaterKinematicViscosityM2s = 1.004e-6;
    if (!(grainDiameterM > 0.0) || !(grainDensityKgM3 > fluidDensityKgM3) || !(fluidDensityKgM3 > 0.0)) return 0.0;
    const double rSub = (grainDensityKgM3 - fluidDensityKgM3) / fluidDensityKgM3;
    const double d2 = grainDiameterM * grainDiameterM;
    const double d3 = d2 * grainDiameterM;
    return (rSub * physics::Gravity * d2) / (C1 * WaterKinematicViscosityM2s + std::sqrt(0.75 * C2 * rSub * physics::Gravity * d3));
}

double rockErodibilityRelative(petrology::Basement basement) {
    const double sigmaT = basement == petrology::Basement::Craton ? CratonGraniteTensileMpa
                        : basement == petrology::Basement::Orogen ? OrogenMetamorphicTensileMpa
                        : basement == petrology::Basement::Arc ? ArcVolcanicTensileMpa
                        : BasaltTensileMpa;
    const double ratio = BasaltTensileMpa / sigmaT;
    return ratio * ratio;
}

double rockErodibilityRelative(petrology::Basement basement, double felsicShare, double cratonKeel) {
    // Sklar & Dietrich (2001) Table 1 & Eq. 1: K ~ sigma_T^(-2).
    // Cratonic shield erodibility resistance scales strictly with depleted cratonKeel maturity (> 0.25;
    // Jordan 1978; Lee et al. 2011) rather than conflating thick young felsic crust with Basement::Craton.
    const double baseSigmaT = basement == petrology::Basement::Arc ? ArcVolcanicTensileMpa
                            : felsicShare > 0.5 ? YoungFelsicTensileMpa
                            : BasaltTensileMpa;
    const double cratonMaturity = std::clamp((cratonKeel - 0.25) / 0.75, 0.0, 1.0);
    const double sigmaT = baseSigmaT + cratonMaturity * (CratonShieldTensileMpa - baseSigmaT);
    const double ratio = BasaltTensileMpa / sigmaT;
    return ratio * ratio;
}

// Mesh-independent stream-power bedrock incision coefficient K * A_eff^0.45 (m/yr per unit slope)
// using hydraulic unit discharge q_ch = Q / W_c(Q) so W_c = 4 sqrt(Q_s) reduces A_eff to Q / r_bar
// on unconstrained channels and scales consistently when channel width is cell-bounded.
double streamPowerRateMYr(double dischargeM3Yr, double maxWidthM) {
    if (!(dischargeM3Yr > 0.0)) return 0.0;
    const double widthM = riverChannelWidthM(dischargeM3Yr, maxWidthM);
    if (!(widthM > 0.0)) return 0.0;
    const double unitDischarge = dischargeM3Yr / widthM;
    const double equivQ = (FluvialChannelWidthCoeff * unitDischarge) * (FluvialChannelWidthCoeff * unitDischarge) / astronomy::JulianYear;
    const double effAreaM2 = equivQ / MeanContinentalRunoffMYr;
    return StockMontgomeryBasaltK * core::approx::pow(effAreaM2, StreamPowerAreaExp);
}

// Unified bedrock incision efficiency per unit stream power k_omega = E / omega (m / (yr * W/m²))
// anchored at Q_ref = 1e11 m³/yr via Stock & Montgomery (1999) and Whipple & Tucker (1999),
// shared by subaerial rivers and submarine turbidity canyons.
double unifiedStreamPowerEfficiency() {
    static const double value = [] {
        constexpr double RefQ = 1.0e11; // m³/yr
        const double qS = RefQ / astronomy::JulianYear;
        const double widthM = FluvialChannelWidthCoeff * std::sqrt(qS);
        const double unitQs = qS / widthM;
        const double ratePerSlopeMYr = StockMontgomeryBasaltK * core::exact::pow(RefQ / MeanContinentalRunoffMYr, StreamPowerAreaExp);
        return ratePerSlopeMYr / (physics::LiquidEquivalentDensity * physics::Gravity * unitQs);
    }();
    return value;
}

// Exact Rouse (1937) / van Rijn (1984) / Davy & Lague (2009) §4.1 near-bed-to-mean
// suspended concentration ratio d*(P) = c_b / c_bar = 1 / (beta + int_beta^1 ((1-xi)/xi * beta/(1-beta))^P dxi)
// at reference bed-layer height beta = z_a / h = 0.05 (van Rijn 1984 §3; Davy & Lague 2009 §4.1).
// Substituting t = ((1-xi)/xi) / lambda (lambda = (1-beta)/beta = 19) and t = x^(4/(P+1)) maps the
// integral smoothly onto [0, 1] for all P >= 0 (rel error < 5e-6 on [0, 1000]), with exact limits
// d*(0) = 1 (well-mixed suspension) and d*(inf) = 1/beta = 20 (collapsed bed-layer settling).
double rouseConcentrationRatio(double rouseNumber) {
    constexpr double RefBedHeightRatio = 0.05; // van Rijn (1984) §3; Davy & Lague (2009) §4.1
    constexpr double Lambda = (1.0 - RefBedHeightRatio) / RefBedHeightRatio;
    if (!(rouseNumber > 0.0)) return 1.0;
    if (!std::isfinite(rouseNumber)) return 1.0 / RefBedHeightRatio;
    // 12-point Gauss-Legendre quadrature on [0, 1] with precomputed log(x) and 2*w*x^3.
    static constexpr std::array<double, 6> HalfX{
        0.1252334085114689, 0.3678314989981802, 0.5873179542866175,
        0.7699026741943047, 0.9041172563704749, 0.9815606342467192
    };
    static constexpr std::array<double, 6> HalfW{
        0.2491470458134028, 0.2334925365383548, 0.2031674267230659,
        0.1600783285433462, 0.1069393259953184, 0.0471753363865118
    };
    struct GlNode { double logX; double weightX3; };
    static const std::array<GlNode, 12> nodes = [] {
        std::array<GlNode, 12> out{};
        for (size_t k = 0; k < 6; ++k) {
            const double xLo = 0.5 * (1.0 - HalfX[5 - k]);
            const double xHi = 0.5 * (1.0 + HalfX[k]);
            const double wLo = 0.5 * HalfW[5 - k];
            const double wHi = 0.5 * HalfW[k];
            out[k] = {core::exact::log(xLo), 2.0 * wLo * xLo * xLo * xLo};
            out[6 + k] = {core::exact::log(xHi), 2.0 * wHi * xHi * xHi * xHi};
        }
        return out;
    }();
    const double p = 2.0 / (rouseNumber + 1.0);
    const double expScale = 2.0 * p;
    double sum = 0.0;
    for (const auto& node : nodes) {
        const double t = core::exact::exp(expScale * node.logX);
        const double denom = 1.0 + Lambda * t;
        sum += node.weightX3 / (denom * denom);
    }
    const double cMeanOverCb = RefBedHeightRatio + Lambda * p * sum;
    return std::clamp(1.0 / cMeanOverCb, 1.0, 1.0 / RefBedHeightRatio);
}

// Effective net in-channel suspended settling velocity (m/yr) combining Ferguson & Church (2004)
// Eq. 4 universal settling velocity w_s(D) with Rouse (1937) / van Rijn (1984) §3 /
// Davy & Lague (2009) §4.1 depth-averaged concentration ratio d*(P) for P = w_s / (kappa * u_*),
// where u_* = sqrt(g h S) from Manning's equation (Manning 1890; Chow 1959; credits/landscape.md).
double channelClassSettlingMYr(double grainDiameterM, double grainDensityKgM3,
                               double dischargeM3Yr, double widthM, double slope) {
    constexpr double VonKarman = 0.41;
    constexpr double MaxRouseDStar = 20.0; // exact 1 / beta limit at beta = 0.05
    const double wsMs = fergusonChurchSettlingMs(grainDiameterM, grainDensityKgM3, physics::LiquidEquivalentDensity);
    if (!(wsMs > 0.0)) return 0.0;
    if (!(dischargeM3Yr > 0.0) || !(widthM > 0.0)) return wsMs * astronomy::JulianYear;
    if (!(slope > 0.0)) return MaxRouseDStar * wsMs * astronomy::JulianYear;
    const double qS = dischargeM3Yr / astronomy::JulianYear;
    const double depthM = core::approx::pow(BedRoughness * qS / (widthM * std::sqrt(slope)), 0.6);
    const double uStarMs = std::sqrt(physics::Gravity * depthM * slope);
    const double dStar = uStarMs > 0.0 ? rouseConcentrationRatio(wsMs / (VonKarman * uStarMs)) : MaxRouseDStar;
    return wsMs * dStar * astronomy::JulianYear;
}

double channelEffectiveSettlingMYr(double dischargeM3Yr, double widthM, double slope) {
    return channelClassSettlingMYr(GrainClassDiameterM[GrainSilt], petrology::FelsicDensity,
                                   dischargeM3Yr, widthM, slope);
}

// Compute per-class SPACE passage fractions for all 4 Wentworth grain classes (clay, silt,
// sand, gravel) using Ferguson & Church (2004) Eq. 4 settling velocity w_s(D) and Rouse (1937)
// depth-averaged concentration ratio d*(P) weighted by BankfullFloodIntermittency.
void channelGrainPassages(double dischargeM3Yr, double widthM, double reach, double slope,
                          std::array<SedimentPassage, GrainClassCount>& felsicOut,
                          std::array<SedimentPassage, GrainClassCount>& basaltOut) {
    constexpr double VonKarman = 0.41;
    constexpr double MaxRouseDStar = 20.0;
    static const std::array<double, GrainClassCount> WsFelsicMs = [] {
        std::array<double, GrainClassCount> out{};
        for (size_t c = 0; c < GrainClassCount; ++c)
            out[c] = fergusonChurchSettlingMs(GrainClassDiameterM[c], petrology::FelsicDensity, physics::LiquidEquivalentDensity);
        return out;
    }();
    static const std::array<double, GrainClassCount> WsBasaltMs = [] {
        std::array<double, GrainClassCount> out{};
        for (size_t c = 0; c < GrainClassCount; ++c)
            out[c] = fergusonChurchSettlingMs(GrainClassDiameterM[c], petrology::BasaltDensity, physics::LiquidEquivalentDensity);
        return out;
    }();
    double uStarMs = 0.0;
    if (dischargeM3Yr > 0.0 && widthM > 0.0 && slope > 0.0) {
        const double qS = dischargeM3Yr / astronomy::JulianYear;
        const double depthM = core::approx::pow(BedRoughness * qS / (widthM * std::sqrt(slope)), 0.6);
        uStarMs = std::sqrt(physics::Gravity * depthM * slope);
    }
    const double bedArea = widthM * std::max(reach, 1.0);
    const double invRefSettling = 1.0 / FluvialSettlingMPerYear;
    const auto computePassage = [&](double wsMs) -> SedimentPassage {
        const double dStar = !(dischargeM3Yr > 0.0) || !(widthM > 0.0) ? 1.0
            : (!(slope > 0.0) || !(uStarMs > 0.0) ? MaxRouseDStar : rouseConcentrationRatio(wsMs / (VonKarman * uStarMs)));
        const double vSettleMYr = BankfullFloodIntermittency * wsMs * dStar * astronomy::JulianYear;
        return sedimentPassage(dischargeM3Yr, bedArea * (vSettleMYr * invRefSettling));
    };
    for (size_t c = 0; c < GrainClassCount; ++c) {
        felsicOut[c] = computePassage(WsFelsicMs[c]);
        basaltOut[c] = computePassage(WsBasaltMs[c]);
    }
}

} // namespace detail

SedimentPassage sedimentPassage(double dischargeM3Yr, double bedAreaM2) {
    if (dischargeM3Yr <= 0.0) return {};
    // Integrate SPACE Eqs. 3 and 11 with constant discharge and uniform
    // entrainment over the reach. Local load travels only its remaining length.
    const double settling = FluvialSettlingMPerYear * (bedAreaM2 / dischargeM3Yr);
    if (settling <= 0.0) return {1.0, 1.0};
    const double e1 = core::exact::expm1(-settling);
    return {1.0 + e1, -e1 / settling};
}

} // namespace derivean::hydrology
