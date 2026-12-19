#pragma once

#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <cstdint>

namespace derivean::simulation::planetColumns {

inline constexpr std::uint32_t planetColumnsInitializationVersion = 100U;

// Self-compressed planetary mean densities (PREM, Dziewonski & Anderson 1981; docs/credits.md).
inline constexpr double meanCompressedCoreDensityKilogramsPerCubicMeter = 10980.0;
inline constexpr double meanCompressedSilicateDensityKilogramsPerCubicMeter = 4475.0;

// Upper-mantle, basalt, and felsic reference densities directly from our credited material EOS catalog.
inline constexpr double referenceMantleDensityKilogramsPerCubicMeter =
    thermodynamics::forsteriteEquationOfState.referenceDensityKilogramsPerCubicMeter;
inline constexpr double referenceBasaltDensityKilogramsPerCubicMeter =
    thermodynamics::basaltEquationOfState.referenceDensityKilogramsPerCubicMeter;
inline constexpr double referenceFelsicDensityKilogramsPerCubicMeter =
    thermodynamics::felsicEquationOfState.referenceDensityKilogramsPerCubicMeter;

// Mantle and crustal specific heats, latent heat, thermal conductivity, and expansivity from credited EOS catalog.
inline constexpr double coreSpecificHeatCapacityJoulesPerKilogramKelvin =
    thermodynamics::ironEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin;
inline constexpr double mantleSpecificHeatCapacityJoulesPerKilogramKelvin =
    thermodynamics::forsteriteEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin;
inline constexpr double crustSpecificHeatCapacityJoulesPerKilogramKelvin =
    thermodynamics::basaltEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin;
inline constexpr double crustLatentHeatOfFusionJoulesPerKilogram =
    thermodynamics::basaltEquationOfState.latentHeatOfFusionJoulesPerKilogram;
inline constexpr double crustSolidusTemperatureKelvin =
    thermodynamics::basaltEquationOfState.solidus.referenceTemperatureKelvin;
inline constexpr double crustLiquidusTemperatureKelvin =
    thermodynamics::basaltEquationOfState.liquidus->referenceTemperatureKelvin;
inline constexpr double crustMeltPercolationThreshold = thermodynamics::basaltEquationOfState.meltPercolationThreshold;
inline constexpr double crustThermalConductivityWattsPerMeterKelvin =
    thermodynamics::basaltEquationOfState.thermalConductivityWattsPerMeterKelvin;
inline constexpr double mantleThermalConductivityWattsPerMeterKelvin =
    thermodynamics::forsteriteEquationOfState.thermalConductivityWattsPerMeterKelvin;
inline constexpr double mantleThermalExpansionCoefficientPerKelvin =
    thermodynamics::forsteriteEquationOfState.thermalExpansionCoefficientPerKelvin;

// Cratonic keel compositional density deficit (Jordan 1978 isopycnic tectosphere, ~1.2% Mg# depletion).
inline constexpr double cratonicKeelDensityDeficitKilogramsPerCubicMeter = 40.0;

// Initial primordial basaltic surface reservoir thickness (7 km standard mafic crust, Christensen & Mooney 1995).
inline constexpr double initialPrimordialBasaltThicknessMeters = 7000.0;
inline constexpr double maximumInitialCrustSilicateMassFraction = 0.10;

// Initial core-mantle temperature excess above upper-mantle potential temperature (adiabat + CMB superheat).
inline constexpr double initialCoreTemperatureExcessKelvin = 1600.0;

// Maximum low-degree initial mantle thermal perturbation scale at mixingAmplitude = 1.0.
inline constexpr double initialThermalPerturbationAmplitudeScaleKelvin = 400.0;

// Physical lithosphere thickness bounds (100 m active magma quench skin .. 250 km thick stagnant lid).
inline constexpr double minimumLithosphereThicknessMeters = 100.0;
inline constexpr double maximumLithosphereThicknessMeters = 250'000.0;

// Valid planetary parameter bounds.
inline constexpr double minimumPlanetMassKilograms = 1.0e21;
inline constexpr double maximumPlanetMassKilograms = 1.0e26;
inline constexpr double minimumIronMassFraction = 0.05;
inline constexpr double maximumIronMassFraction = 0.75;
inline constexpr double minimumInitialPotentialTemperatureKelvin = 300.0;
inline constexpr double maximumInitialPotentialTemperatureKelvin = 6000.0;

// Conservation verification tolerances (Neumaier compensated double-precision sums).
inline constexpr double massConservationRelativeTolerance = 1.0e-12;
inline constexpr double energyConservationRelativeTolerance = 1.0e-11;

} // namespace derivean::simulation::planetColumns
