#include "hydrology/fn/RiversInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "hydrology/constant/Fluvial.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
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

// Effective net in-channel suspended settling velocity (m/yr) combining Ferguson & Church (2004)
// Stokes settling for Wentworth (1922) medium silt (D = 1/32 mm = 31.25 um) with Rouse (1937) /
// Davy & Lague (2009) Eq. 9 turbulent suspension ratio P = w_s / (kappa * u_*), where u_* = sqrt(g h S)
// from Manning's equation (Manning 1890; Chow 1959; credits/landscape.md).
double channelEffectiveSettlingMYr(double dischargeM3Yr, double widthM, double slope) {
    constexpr double VonKarman = 0.41;
    constexpr double MediumSiltDiameterM = 1.0 / 32'000.0; // Wentworth (1922) 1/32 mm medium silt
    static const double WsSiltMs = fergusonChurchSettlingMs(MediumSiltDiameterM, petrology::FelsicDensity, physics::LiquidEquivalentDensity);
    if (!(dischargeM3Yr > 0.0) || !(widthM > 0.0)) return WsSiltMs * astronomy::JulianYear;
    if (!(slope > 0.0)) return 6.0 * WsSiltMs * astronomy::JulianYear;
    const double qS = dischargeM3Yr / astronomy::JulianYear;
    const double depthM = core::approx::pow(BedRoughness * qS / (widthM * std::sqrt(slope)), 0.6);
    const double uStarMs = std::sqrt(physics::Gravity * depthM * slope);
    // Davy & Lague (2009) Eq. 9 / Rouse (1937) near-bed-to-mean concentration ratio
    // d*(P) = 6P / (1 - exp(-6P)) >= 1 (approaches 1 for well-mixed fine silt P << 1,
    // increases with Rouse number P = w_s / (kappa * u_*) in calm stratified flow).
    double dStar = 6.0;
    if (uStarMs > 0.0) {
        const double x = 6.0 * (WsSiltMs / (VonKarman * uStarMs));
        dStar = x < 1.0e-5 ? (1.0 + 0.5 * x) : std::min(6.0, x / (-core::exact::expm1(-x)));
    }
    return WsSiltMs * dStar * astronomy::JulianYear;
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
