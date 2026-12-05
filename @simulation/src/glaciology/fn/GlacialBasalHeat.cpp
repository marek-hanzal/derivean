#include "glaciology/fn/GlacialBasalHeat.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "glaciology/constant/Ice.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::glaciology {
namespace {

double effectiveThermalThicknessM(double h, double netAccumMYr) {
    // Robin (1955) / Paterson (1994) Ch. 10 downward snow-advection Peclet boundary layer.
    // When netAccumMYr <= 0, hThermal == h identically (pure conductive profile).
    const double peclet = netAccumMYr > 0.0 ? (netAccumMYr * h / IceThermalDiffusivityM2Yr) : 0.0;
    return std::max(1.0, h / std::sqrt(1.0 + (2.0 / std::numbers::pi) * peclet));
}

double pressureMeltingPointK(double h, bool airSaturated) {
    const double beta = airSaturated ? ClausiusClapeyronAirSatKPerPa : ClausiusClapeyronPureKPerPa;
    return std::max(IceTriplePointMinK, IceMeltingPointK - beta * IceDensityKgM3 * physics::Gravity * h);
}

} // namespace

double glenRateFactorPa3S(double kelvin) {
    // Cuffey & Paterson (2010) §3.4.6 / Table 3.4 two-regime Arrhenius rate factor:
    // Q_c = 60 kJ/mol below 263.15 K, Q_c = 115 kJ/mol above 263.15 K, anchored at
    // A(263.15 K) = 3.5e-25 Pa^-3 s^-1 (giving A(273.15 K) = 2.4e-24 Pa^-3 s^-1).
    const double t = std::clamp(kelvin, 180.0, IceMeltingPointK);
    const double qAct = t < GlenTransitionKelvin ? ColdIceActivationJMol : WarmIceActivationJMol;
    const double exponent = -(qAct / physics::MolarGasConstant) * (1.0 / t - 1.0 / GlenTransitionKelvin);
    return GlenRateAtTransitionPa3S * core::exact::exp(std::clamp(exponent, -40.0, 10.0));
}

BasalThermalState evaluateBasalThermalState(const BasalThermalInput& in) {
    const double h = std::max(0.0, in.iceThicknessM);
    const double tPmpK = pressureMeltingPointK(h, in.airSaturated);
    if (!(h > 0.0)) {
        const double tSurf = std::min(tPmpK, in.surfaceKelvin);
        return {tPmpK, 0.0, tSurf, in.surfaceKelvin, 0.0, 0.0, 0.0};
    }

    const double hEff = effectiveThermalThicknessM(h, in.netAccumMYr);
    const double qCond = IceConductivityWmK * std::max(0.0, tPmpK - in.surfaceKelvin) / hEff;
    const double qTotal = std::max(0.0, in.geothermalFluxWm2) + std::max(0.0, in.frictionalFluxWm2);
    const double tBasalCondK = in.surfaceKelvin + (qTotal * hEff) / IceConductivityWmK;
    const double qNet = qTotal - qCond;

    // Strict freezing gate: a bed with conductive energy deficit (T_{b,cond} < T_pmp or q_total <= q_cond)
    // has identically zero basal melt and zero temperate sliding factor.
    if (!(qNet > 0.0) || tBasalCondK < tPmpK) {
        return {tPmpK, qCond, std::min(tPmpK, tBasalCondK), tBasalCondK, 0.0, 0.0, 0.0};
    }

    const double meltMYr = (qNet / (IceDensityKgM3 * IceLatentHeatJkg)) * astronomy::JulianYear;
    return {tPmpK, qCond, tPmpK, tBasalCondK, qNet, meltMYr, 1.0};
}

double glenDeformationHeatFluxWm2(double iceThicknessM, double surfaceKelvin,
                                  double geothermalFluxWm2, double basalShearStressPa,
                                  double netAccumMYr, bool airSaturated) {
    const double h = std::max(0.0, iceThicknessM);
    const double tau = std::max(0.0, basalShearStressPa);
    if (!(h > 0.0) || !(tau > 0.0)) return 0.0;
    // SIA shear concentrates in the warm basal boundary layer (Paterson 1994 Ch. 10;
    // Cuffey & Paterson 2010 §8.2 & §9.2): evaluate A(T) at the conductive/Robin basal estimate <= T_pmp.
    constexpr double CreepCoeff = 2.0 / (GlenExponentN + 2.0);
    const double tPmpK = pressureMeltingPointK(h, airSaturated);
    const double hEff = effectiveThermalThicknessM(h, netAccumMYr);
    const double tBasalGeoK = std::min(tPmpK, surfaceKelvin + (std::max(0.0, geothermalFluxWm2) * hEff) / IceConductivityWmK);
    const double tau2 = tau * tau;
    return CreepCoeff * glenRateFactorPa3S(tBasalGeoK) * (tau2 * tau2) * h;
}

BasalThermalState evaluateBasalThermalWithCreep(double iceThicknessM, double surfaceKelvin,
                                                double geothermalFluxWm2, double basalShearStressPa,
                                                double netAccumMYr, bool airSaturated) {
    const double qDefWm2 = glenDeformationHeatFluxWm2(
        iceThicknessM, surfaceKelvin, geothermalFluxWm2, basalShearStressPa, netAccumMYr, airSaturated);
    return evaluateBasalThermalState({
        .iceThicknessM = iceThicknessM,
        .surfaceKelvin = surfaceKelvin,
        .geothermalFluxWm2 = geothermalFluxWm2,
        .frictionalFluxWm2 = qDefWm2,
        .netAccumMYr = netAccumMYr,
        .airSaturated = airSaturated,
    });
}

BasalSlidingThermalState evaluateBasalThermalWithSliding(double iceThicknessM, double surfaceKelvin,
                                                         double geothermalFluxWm2, double basalShearStressPa,
                                                         double netAccumMYr, bool airSaturated,
                                                         double maxSlideSpeedMYr) {
    const double h = std::max(0.0, iceThicknessM);
    const double tauB = std::clamp(basalShearStressPa, 0.0, IceBasalYieldStressPa);
    const double qDefWm2 = glenDeformationHeatFluxWm2(
        h, surfaceKelvin, geothermalFluxWm2, tauB, netAccumMYr, airSaturated);
    const BasalThermalState preSlide = evaluateBasalThermalState({
        .iceThicknessM = h,
        .surfaceKelvin = surfaceKelvin,
        .geothermalFluxWm2 = geothermalFluxWm2,
        .frictionalFluxWm2 = qDefWm2,
        .netAccumMYr = netAccumMYr,
        .airSaturated = airSaturated,
    });
    if (!(h > 0.0) || !(preSlide.warmBedFactor > 0.0)) {
        return {preSlide, tauB, qDefWm2, 0.0, 0.0};
    }

    // Temperate bed at T_pmp: Weertman basal sliding dissipates q_slide = tau_b * u_slide
    // directly as basal latent heat (Rezvanbehbahani et al. 2019 §5; Cuffey & Paterson 2010 §9.2).
    double uTempMYr = WeertmanSlidingCoeff * tauB * tauB;
    if (maxSlideSpeedMYr >= 0.0) uTempMYr = std::min(uTempMYr, maxSlideSpeedMYr);
    const double uSlideMYr = uTempMYr * preSlide.warmBedFactor;
    const double qSlideWm2 = tauB * (uSlideMYr / astronomy::JulianYear);
    const BasalThermalState postSlide = evaluateBasalThermalState({
        .iceThicknessM = h,
        .surfaceKelvin = surfaceKelvin,
        .geothermalFluxWm2 = geothermalFluxWm2,
        .frictionalFluxWm2 = qDefWm2 + qSlideWm2,
        .netAccumMYr = netAccumMYr,
        .airSaturated = airSaturated,
    });
    return {postSlide, tauB, qDefWm2, uSlideMYr, qSlideWm2};
}

} // namespace derivean::glaciology
