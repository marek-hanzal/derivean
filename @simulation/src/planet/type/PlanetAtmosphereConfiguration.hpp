#pragma once

#include "material/constant/ThermodynamicConstants.hpp"

namespace derivean::simulation::planet {

// Authoritative physical parameters for the 2-layer dry hydrostatic planetary atmosphere on SCVT
// (Pierrehumbert 2010 Ch. 3-4; Vallis 2017 Ch. 3; Garratt 1992 Ch. 4-5 & 9).
// Scope (#380 / #383): dry gaseous two-layer column (lower boundary/tropospheric layer + upper
// tropospheric/stratospheric layer). Water vapor, clouds, and precipitation are deferred to #102 / #250.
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
};

} // namespace derivean::simulation::planet
