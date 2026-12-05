#pragma once

namespace derivean::glaciology {

// Inputs to the closed steady ice-bed basal thermal energy balance
// (Paterson 1994 Ch. 10; Cuffey & Paterson 2010 §9.2; Robin 1955, docs/credits/ice.md).
struct BasalThermalInput {
    double iceThicknessM{};     // m, grounded ice thickness h_ice
    double surfaceKelvin{};     // K, ice-surface temperature T_surf
    double geothermalFluxWm2{}; // W/m^2, basal geothermal heat flux q_geo
    double frictionalFluxWm2{}; // W/m^2, internal strain / basal sliding dissipation q_fric
    double netAccumMYr{};       // m/yr, optional surface snow accumulation for Robin (1955) Peclet boundary layer
    bool airSaturated{false};   // false: pure ice beta_CC = 7.42e-8 K/Pa; true: air-saturated 9.8e-8 K/Pa
};

// Closed basal thermal energy state. Whenever q_geo + q_fric <= q_cond (equivalently T_{b,cond} < T_pmp),
// the bed is strictly frozen: basalMeltMPerYr == 0.0 and warmBedFactor == 0.0.
struct BasalThermalState {
    double pressureMeltingK{};     // K, Clausius-Clapeyron pressure-melting point T_pmp
    double conductiveFluxWm2{};    // W/m^2, upward conductive heat loss q_cond at T_pmp
    double basalTempK{};           // K, physical basal temperature clamped <= T_pmp
    double conductiveBasalTempK{}; // K, unclamped steady conductive basal temperature T_{b,cond}
    double netBasalFluxWm2{};      // W/m^2, excess latent heat flux max(0, q_geo + q_fric - q_cond)
    double basalMeltMPerYr{};      // m/yr of ice melted at bed (strictly 0.0 on frozen beds)
    double warmBedFactor{};        // 0.0 (frozen bed) or 1.0 (temperate bed at T_pmp)
};

// Arrhenius Glen (1955) / Cuffey & Paterson (2010 Table 3.4) creep rate factor A(T) in Pa^-3 s^-1.
double glenRateFactorPa3S(double kelvin);

// Evaluates the exact closed ice-bed basal thermal energy balance with strict freezing gate.
BasalThermalState evaluateBasalThermalState(const BasalThermalInput& in);

// Internal Glen (1955) creep strain-heating flux q_def = (2/(n+2)) A(T_b,geo) tau_b^4 h (W/m^2)
// evaluated at the conductive/Robin basal temperature T_b,geo <= T_pmp
// (Paterson 1994 Ch. 10; Cuffey & Paterson 2010 §8.2 & §9.2).
double glenDeformationHeatFluxWm2(double iceThicknessM, double surfaceKelvin,
                                  double geothermalFluxWm2, double basalShearStressPa,
                                  double netAccumMYr = 0.0, bool airSaturated = false);

// Evaluates the closed basal thermal balance including internal Glen creep dissipation prior to
// sliding onset; single shared owner for ice-sheet dynamics (StepGlaciology / ShallowIceFlow)
// and glacial erosion (GlacialErosion).
BasalThermalState evaluateBasalThermalWithCreep(double iceThicknessM, double surfaceKelvin,
                                                double geothermalFluxWm2, double basalShearStressPa,
                                                double netAccumMYr = 0.0, bool airSaturated = false);

// Unified basal thermal + Weertman sliding state (Weertman 1957; Paterson 1994 Ch. 10;
// Cuffey & Paterson 2010 §8.2 & §9.2; Rezvanbehbahani et al. 2019 §5, docs/credits/ice.md).
// On frozen beds (pre-sliding q_geo + q_def <= q_cond), sliding speed, sliding frictional heat,
// and basal melt are strictly zero. On temperate beds, frictional sliding dissipation
// q_slide = tau_b * u_slide is included in basalMeltMPerYr so mass balance and erosion match.
struct BasalSlidingThermalState {
    BasalThermalState thermal{};
    double basalShearStressPa{};     // Pa, clamped <= IceBasalYieldStressPa
    double deformationHeatFluxWm2{}; // W/m^2, internal Glen creep dissipation q_def
    double slideSpeedMYr{};          // m/yr, Weertman basal sliding velocity (0 on frozen beds)
    double slidingHeatFluxWm2{};     // W/m^2, basal sliding dissipation tau_b * u_slide
};

BasalSlidingThermalState evaluateBasalThermalWithSliding(double iceThicknessM, double surfaceKelvin,
                                                         double geothermalFluxWm2, double basalShearStressPa,
                                                         double netAccumMYr = 0.0, bool airSaturated = false,
                                                         double maxSlideSpeedMYr = -1.0);

} // namespace derivean::glaciology
