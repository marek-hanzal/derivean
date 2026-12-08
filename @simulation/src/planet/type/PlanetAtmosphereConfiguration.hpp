#pragma once

#include "material/constant/ThermodynamicConstants.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

// Authoritative physical parameters for the 2-layer dry hydrostatic planetary atmosphere on SCVT
// (Pierrehumbert 2010 Ch. 3-4; Vallis 2017 Ch. 3; Garratt 1992 Ch. 4-5 & 9; Held & Suarez 1994).
// Scope (#380 / #383 / #384): dry gaseous two-layer column (lower boundary/tropospheric layer + upper
// tropospheric/stratospheric layer) with radiative-convective balance and horizontal/vertical wind dynamics.
// Water vapor, clouds, and precipitation are deferred to #102 / #250.
struct PlanetAtmosphereConfiguration {
    // Initial hydrostatic surface pressure [Pa] (Earth sea-level reference 101,325 Pa).
    // Setting 0.0 Pa seeds an airless vacuum planet ready to receive conservative outgassing (#102 / #18).
    double initialReferenceSurfacePressurePascals = 101325.0;

    // Reference surface pressure [Pa] at which longwaveOpticalDepth and shortwaveOpticalDepth are defined.
    // Mass absorption coefficients equal opticalDepth / (referenceSurfacePressure / surfaceGravity),
    // so optical depth scales linearly with local column mass and vanishes identically when mass == 0.
    double opticalDepthReferenceSurfacePressurePascals = 101325.0;

    // Dry gas mean molar mass [kg/mol] (Earth dry N2/O2 reference 0.0289647 kg/mol -> R_d ~= 287.055 J/(kg*K))
    // and isobaric specific heat capacity c_p [J/(kg*K)] (Earth dry air 1004.0 J/(kg*K)).
    double molarMassKilogramsPerMole = 0.0289647;
    double specificHeatCapacityJoulesPerKilogramKelvin = 1004.0;

    // Two-stream grey broadband vertical optical depths at opticalDepthReferenceSurfacePressurePascals
    // (Pierrehumbert 2010 Ch. 3-4).
    double longwaveOpticalDepth = 1.8;
    double shortwaveOpticalDepth = 0.08;
    // Hemispheric diffusivity multiplier applied to longwaveOpticalDepth: 1.0 treats longwaveOpticalDepth
    // directly as the Pierrehumbert (2010, Section 4.3) flux optical depth; 1.66 applies the Elsasser factor.
    double longwaveDiffusivityFactor = 1.0;

    // Initial mass fraction assigned to the lower boundary/tropospheric layer (binary dyadic 0.5 for exact
    // FP32/FP64 split). The upper tropospheric/stratospheric layer receives (1.0 - lowerLayerMassFraction).
    double lowerLayerMassFraction = 0.5;

    // Bulk aerodynamic surface-to-lower-layer sensible heat transfer parameters (Garratt 1992 Ch. 4-5 & 9):
    // F_sensible = nearSurfaceAirDensity * specificHeatCapacity * sensibleHeatTransferCoefficient
    //              * sqrt(|lowerLayerVelocity|^2 + minimumSurfaceWindSpeed^2) * (T_surface - T_lower).
    // Setting sensibleHeatTransferCoefficient = 0.0 isolates pure radiative balance (Pierrehumbert 2010).
    double sensibleHeatTransferCoefficient = 0.0012;
    double minimumSurfaceWindSpeedMetersPerSecond = 1.0;

    // Conservative dry adiabatic convective adjustment between lower and upper layers (Pierrehumbert 2010 Ch. 4):
    // Triggers strictly one-sided when upperLayerTemperature < ExnerRatio * lowerLayerTemperature.
    // Timescale <= 0.0 applies instantaneous neutral adjustment; > 0.0 relaxes exponentially.
    bool enableDryConvectiveAdjustment = true;
    double convectiveAdjustmentTimescaleSeconds = 1800.0;

    // Initial atmospheric temperature seeding [K]:
    // Negative sentinel initializes lower layer at local initial surface temperature (clamped to bounds)
    // and upper layer on the neutral dry adiabat (ExnerRatio * lowerLayerTemperature, clamped to bounds).
    // Non-negative value sets a uniform initial layer temperature [K].
    double initialLowerLayerTemperatureKelvin = -1.0;
    double initialUpperLayerTemperatureKelvin = -1.0;

    // Physical temperature bounds [K] matching the planetary continuum limits.
    double minimumAtmosphereTemperatureKelvin = material::cosmicMicrowaveBackgroundTemperatureKelvin;
    double maximumAtmosphereTemperatureKelvin = 3200.0;

    // Issue #384: 2-layer SCVT horizontal/vertical atmospheric wind dynamics (Vallis 2017 Ch. 3;
    // Audusse et al. 2004; Garratt 1992; Held & Suarez 1994). Active whenever enablePlanetaryAtmosphere
    // and enableAtmosphericDynamics are both true (set false for column-only radiative/outgassing isolation).
    bool enableAtmosphericDynamics = true;
    // Quadratic turbulent surface momentum drag C_D applied strictly to the lower boundary layer (Garratt 1992).
    double surfaceMomentumDragCoefficient = 0.0020;
    // Orographic form drag coefficient and relief scale height applied to the lower layer over elevated terrain.
    double orographicDragCoefficient = 0.0020;
    double orographicDragScaleHeightMeters = 4000.0;
    // Optional upper-layer Rayleigh damping timescale [s] (<= 0.0 keeps upper layer quasi-frictionless for jet streams).
    double upperLayerRayleighDampingTimescaleSeconds = 0.0;
    // Conservative vertical mass overturning timescale [s] relaxing sigma-layer mass excess (<= 0.0 disables).
    double verticalMassExchangeTimescaleSeconds = 3600.0;
    // Conservative turbulent vertical momentum shear-mixing timescale [s] between lower and upper layers (<= 0.0 disables).
    double verticalMomentumMixingTimescaleSeconds = 86400.0;
    // Deterministic CFL substep stability controls for SCVT explicit finite-volume dynamics.
    double maximumAtmosphereCourantNumber = 0.42;
    double maximumEdgeOutflowDonorFraction = 0.15;
    double minimumRegularizationColumnMassKilogramsPerSquareMeter = 1.0e-3;
    double referenceDynamicsWindSpeedAllowanceMetersPerSecond = 100.0;
    std::uint32_t maximumDynamicsSubstepsPerDispatch = 1024U;

    // Issue #385: 2-layer conservative SCVT atmospheric tracer carrier (Zalesak 1979; LeVeque 2002;
    // Robock 2000; Timmreck 2012) prepared for the #362/#364 two-component volcanic carrier
    // (lower-layer fast-settling tephra + upper-layer slow stratospheric aerosol with Beer-Lambert attenuation).
    bool enableAtmosphericTracerTransport = true;
    // False keeps Layer 1 (tephra) and Layer 2 (stratospheric aerosol) species separate across vertical air overturning;
    // true advects a single passive two-layer tracer across vertical overturning to preserve uniform mixing ratio.
    bool enableVerticalTracerExchange = false;
    // Exponential gravitational deposition timescale [s] for lower-layer tracer (<= 0.0 disables sedimentation).
    // Default 86,400 s (1 day) reflects hours-to-days tropospheric tephra fallout (Robock 2000).
    double lowerLayerTracerSedimentationTimescaleSeconds = 86400.0;
    // Exponential stratospheric removal timescale [s] for upper-layer tracer (<= 0.0 disables removal).
    // Default 31,557,600 s (1 Julian year) reflects stratospheric sulfate aerosol residence time (Robock 2000; Timmreck 2012).
    double upperLayerTracerRemovalTimescaleSeconds = 31557600.0;
    // Broadband shortwave Beer-Lambert specific mass extinction cross-sections [m^2/kg] (<= 0.0 disables attenuation).
    // tau_tracer = kappa_lower * m_lower_suspended + kappa_upper * m_upper_suspended, S_effective = S_0 * exp(-tau_tracer).
    double lowerLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram = 50.0;
    double upperLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram = 3000.0;
    // Numerical positivity floor [kg/m^2] and optical-depth ceiling preventing transcendental overflow.
    double minimumTracerMassRegularizationKilogramsPerSquareMeter = 1.0e-12;
    double maximumTracerOpticalDepth = 50.0;
};

} // namespace derivean::simulation::planet
