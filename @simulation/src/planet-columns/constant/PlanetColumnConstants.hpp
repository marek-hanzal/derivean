#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <cstdint>

namespace derivean::simulation::planetColumns {

// Bumped to 110U after aligning post-magma-ocean primordial mafic crust thickness and core CMB superheat with
// post-quench decompression-melting and rheological lock-up equilibrium, smooth Moho P-T eclogite stability,
// Archean mantle viscosity/convection calibration, and total-crust continental freeboard & passive-margin geodynamics.
inline constexpr std::uint32_t planetColumnsInitializationVersion = 110U;

// Intentional simplification (replaces full 1D self-gravitating Murnaghan/Birch-Murnaghan hydrostatic integration of
// Seager et al. 2007): fixed Earth-PREM self-compressed mean densities (Dziewonski & Anderson 1981; docs/credits.md).
// Validity range: ~0.5..2.0 Earth masses (within ~3% of full hydrostatic radius); outside this range self-compression
// shifts planetary radius and surface gravity.
inline constexpr double meanCompressedCoreDensityKilogramsPerCubicMeter = 10980.0;
inline constexpr double meanCompressedSilicateDensityKilogramsPerCubicMeter = 4475.0;

// Upper-mantle, basalt, felsic, metallic iron, and water reference densities directly from our credited material EOS
// catalog.
inline constexpr double referenceMantleDensityKilogramsPerCubicMeter =
    thermodynamics::forsteriteEquationOfState.referenceDensityKilogramsPerCubicMeter;
inline constexpr double referenceBasaltDensityKilogramsPerCubicMeter =
    thermodynamics::basaltEquationOfState.referenceDensityKilogramsPerCubicMeter;
inline constexpr double referenceFelsicDensityKilogramsPerCubicMeter =
    thermodynamics::felsicEquationOfState.referenceDensityKilogramsPerCubicMeter;
inline constexpr double referenceIronDensityKilogramsPerCubicMeter =
    thermodynamics::ironEquationOfState.referenceDensityKilogramsPerCubicMeter;
inline constexpr double referenceWaterDensityKilogramsPerCubicMeter =
    thermodynamics::waterEquationOfState.referenceDensityKilogramsPerCubicMeter /
    (1.0 + thermodynamics::waterEquationOfState.meltingExpansionFraction);

// Mantle and crustal specific heats, latent heats, conductivities, and thermal expansivity from credited EOS catalog.
inline constexpr double coreSpecificHeatCapacityJoulesPerKilogramKelvin =
    thermodynamics::ironEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin;
inline constexpr double mantleSpecificHeatCapacityJoulesPerKilogramKelvin =
    thermodynamics::forsteriteEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin;
inline constexpr double basaltSpecificHeatCapacityJoulesPerKilogramKelvin =
    thermodynamics::basaltEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin;
inline constexpr double felsicSpecificHeatCapacityJoulesPerKilogramKelvin =
    thermodynamics::felsicEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin;
inline constexpr double crustSpecificHeatCapacityJoulesPerKilogramKelvin =
    basaltSpecificHeatCapacityJoulesPerKilogramKelvin;
inline constexpr double basaltLatentHeatOfFusionJoulesPerKilogram =
    thermodynamics::basaltEquationOfState.latentHeatOfFusionJoulesPerKilogram;
inline constexpr double felsicLatentHeatOfFusionJoulesPerKilogram =
    thermodynamics::felsicEquationOfState.latentHeatOfFusionJoulesPerKilogram;
inline constexpr double crustLatentHeatOfFusionJoulesPerKilogram = basaltLatentHeatOfFusionJoulesPerKilogram;
inline constexpr double basaltSolidusTemperatureKelvin =
    thermodynamics::basaltEquationOfState.solidus.referenceTemperatureKelvin;
inline constexpr double basaltLiquidusTemperatureKelvin =
    thermodynamics::basaltEquationOfState.liquidus->referenceTemperatureKelvin;
inline constexpr double felsicSolidusTemperatureKelvin =
    thermodynamics::felsicEquationOfState.solidus.referenceTemperatureKelvin;
inline constexpr double felsicLiquidusTemperatureKelvin =
    thermodynamics::felsicEquationOfState.liquidus->referenceTemperatureKelvin;
inline constexpr double crustSolidusTemperatureKelvin = basaltSolidusTemperatureKelvin;
inline constexpr double crustLiquidusTemperatureKelvin = basaltLiquidusTemperatureKelvin;
inline constexpr double crustMeltPercolationThreshold = thermodynamics::basaltEquationOfState.meltPercolationThreshold;
inline constexpr double crustThermalConductivityWattsPerMeterKelvin =
    thermodynamics::basaltEquationOfState.thermalConductivityWattsPerMeterKelvin;
inline constexpr double mantleThermalConductivityWattsPerMeterKelvin =
    thermodynamics::forsteriteEquationOfState.thermalConductivityWattsPerMeterKelvin;
inline constexpr double mantleThermalExpansionCoefficientPerKelvin =
    thermodynamics::forsteriteEquationOfState.thermalExpansionCoefficientPerKelvin;

// Planetary surface-hydration scale and liquid-water thermal stability window shared identically by plate-tectonic
// hydrothermal fault weakening (Tackley 2000; Kohlstedt, Evans & Mackwell 1995) and oceanic elastic-core flexure
// (Watts 2001; Mackwell, Zimmerman & Kohlstedt 1998; Sandwell & Schubert 1992; Wagner & Pruss 2002 IAPWS-95):
//  - Scale-free accessible water mass fraction relative to planetary silicate mass (half-saturation 1e-5).
//  - Cold freezing ramp [253.15 K, 273.15 K] (-20 C to 0 C): below 253.15 K surface H2O is locked as solid cryosphere
//    (e.g., Mars at ~210 K), shutting off seafloor hydrothermal circulation cleanly to 0.0.
//  - Supercritical steam cutoff [587.096 K, 647.096 K] (T_crit - 60 K to IAPWS-95 critical point T_crit = 647.096 K):
//    above T_crit liquid water cannot condense at any pressure (e.g., Venus at ~735 K), desiccating cleanly to 0.0.
inline constexpr double hydrationHalfSaturationWaterMassFraction = 1.0e-5;
inline constexpr double planetaryHydrationFreezingLowerTemperatureKelvin = 253.15;
inline constexpr double planetaryHydrationFreezingUpperTemperatureKelvin = 273.15;
inline constexpr double planetaryHydrationSupercriticalTransitionWidthKelvin = 60.0;
inline constexpr double planetaryHydrationSupercriticalUpperTemperatureKelvin =
    atmosphereState::waterCriticalPointTemperatureKelvin;
inline constexpr double planetaryHydrationSupercriticalLowerTemperatureKelvin =
    planetaryHydrationSupercriticalUpperTemperatureKelvin - planetaryHydrationSupercriticalTransitionWidthKelvin;

// Depleted Archean/Proterozoic cratonic harzburgite keel compositional density deficit (Jordan 1978 Nature
// 274:544-548; Jordan 1988 J. Petrol. Special Vol. 11-37: ~1.3-2.0% / 43-66 kg/m^3, canonical ~1.8% = 60 kg/m^3;
// Lee 2003 JGR 108(B9):2441; Lee, Luffi & Chin 2011 Annu. Rev. Earth Planet. Sci. 39:59-90): matches cold sub-Moho
// conductive mantle thermal excess (~51-59 kg/m^3) for genuine Jordan isopycnic neutrality across 0..200 km roots.
inline constexpr double cratonicKeelDensityDeficitKilogramsPerCubicMeter = 60.0;

// Cratonic keel dehydration and viscosity stiffening characteristic scale (Lenardic, Moresi & Muhlhaus 2003, JGR 108,
// 2303; Burov & Diament 1995): shared by plate-tectonic craton stiffening and continental elastic-core flexure.
inline constexpr double cratonicKeelStiffeningScaleMeters = 60'000.0;

// Bourdin-Francfort-Marigo (2000, 2008) AT1 phase-field plate-boundary regularization length l_0 = 90 km: distributes
// flexural trench/orogen damage transitions smoothly across ~150-220 km boundary belts (~1-2 L6 cells, matching
// terrestrial plate-boundary widths) without triggering sideways viscous halo broadening or 1-pixel knife cliffs.
inline constexpr double plateBoundaryPhaseFieldWidthMeters = 90'000.0;

// Thermal remelting timescale for smooth lithosphere thinning and partial-melt damage annealing above rheological
// lock-up (~10 kyr convective erosion).
inline constexpr double moltenLithosphereErosionTimescaleSeconds = 1.0e4 * chronology::secondsPerJulianYear;

// Reference modern oceanic mafic crust thickness floor (7.0 km, White, McKenzie & O'Nions 1992) and adiabatic
// decompression-melting ceiling for post-magma-ocean primordial mafic crust (25.0 km, Herzberg, Condie & Korenaga
// 2010; Korenaga 2008; Stolper et al. 1981 3.5 GPa neutral buoyancy; Katz, Spiegelman & Langmuir 2003 F <= 0.22).
inline constexpr double initialPrimordialBasaltThicknessMeters = 7000.0;
inline constexpr double maximumPrimordialBasaltThicknessMeters = 25'000.0;
inline constexpr double initialPrimordialRidgeLidThicknessMeters = 6'000.0;
inline constexpr double decompressionMeltMaximumPressurePascals = 3.5e9;
inline constexpr double maximumMantleBasaltMeltFertilityFraction = 0.22;
inline constexpr double maximumInitialCrustSilicateMassFraction = 0.10;

// Intentional simplification (replaces deep-mantle self-compressed Gruneisen integration of Anderson 1995 / Katsura
// et al. 2010): effective depth-averaged compression reduction factor (~0.65) on surface mantle thermal expansivity
// alpha_0 when computing the whole-mantle adiabatic temperature ratio exp(0.65 * alpha_0 * g * D_m / c_p).
// Yields ~1.0e3 K adiabat at 1650 K Earth mantle, ~1.4e3 K at 2400 K, and scales automatically to Moon/super-Earth.
inline constexpr double mantleAdiabatCompressionReductionFactor = 0.65;
// Initial super-adiabatic CMB thermal excess relative to the post-magma-ocean lock-up lower-mantle adiabat (~480 K,
// inside the physical 300-500 K post-magma-ocean CMB superheat range; Lay et al. 2008; Labrosse 2015; Nimmo 2015).
inline constexpr double initialCoreSuperheatAboveLowerMantleKelvin = 480.0;

// Maximum low-degree initial mantle thermal perturbation scale at mixingAmplitude = 1.0 (user-scaled seed amplitude).
inline constexpr double initialThermalPerturbationAmplitudeScaleKelvin = 400.0;

// Physical thermal lithosphere bounds and common Pratt isostatic compensation depth (250 km cratonic tectosphere).
inline constexpr double minimumLithosphereThicknessMeters = 100.0;
inline constexpr double maximumLithosphereThicknessMeters = 250'000.0;
inline constexpr double isostaticCompensationDepthMeters = maximumLithosphereThicknessMeters;

// Surface-accessibility thresholds distinguishing an exposed or thin-lid molten magma surface from deep radiogenic
// or lower-crustal partial melt insulated beneath a cool solid lithosphere lid.
inline constexpr double surfaceAccessibleFluidLidTemperatureKelvin = 800.0;
inline constexpr double surfaceAccessibleFluidLidThicknessMeters = 5'000.0;
inline constexpr double activeFluidLidMeltMobilityThreshold = 0.05;

// Valid planetary parameter bounds.
inline constexpr double minimumPlanetMassKilograms = 1.0e21;
inline constexpr double maximumPlanetMassKilograms = 1.0e26;
inline constexpr double minimumIronMassFraction = 0.05;
inline constexpr double maximumIronMassFraction = 0.75;
inline constexpr double minimumInitialPotentialTemperatureKelvin = 300.0;
inline constexpr double maximumInitialPotentialTemperatureKelvin = 6000.0;

// Conservation verification tolerances (Neumaier compensated double-precision sums) and canonical field bounds.
inline constexpr double massConservationRelativeTolerance = 1.0e-12;
inline constexpr double energyConservationRelativeTolerance = 1.0e-11;
inline constexpr double maximumBrittleDamageValue = 0.999;
inline constexpr double maximumEvaporiteThicknessMeters = 120.0;
inline constexpr double maximumVolcanicEdificeThicknessMeters = 12'000.0;
inline constexpr double maximumGlacialErosionDepthMeters = 6'000.0;

} // namespace derivean::simulation::planetColumns
