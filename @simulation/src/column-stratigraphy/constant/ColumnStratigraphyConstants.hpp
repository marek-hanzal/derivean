#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <array>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

// Maximum conserved stratigraphic horizon units per Voronoi column, ordered from basal Moho (0) to exposed surface
// (activeUnitCount - 1).
inline constexpr std::uint32_t maximumStratigraphicUnitsPerColumn = 16U;

// Solid grain densities [kg/m^3] from credited EOS catalog, Sclater & Christie (1980, JGR 85:3711-3739 Table 1),
// Morse & Mackenzie (1990), and Warren (2010).
inline constexpr double maficGrainDensityKilogramsPerCubicMeter =
    thermodynamics::basaltEquationOfState.referenceDensityKilogramsPerCubicMeter;
inline constexpr double felsicGrainDensityKilogramsPerCubicMeter =
    thermodynamics::felsicEquationOfState.referenceDensityKilogramsPerCubicMeter;
inline constexpr double coarseClasticGrainDensityKilogramsPerCubicMeter = 2'650.0;
inline constexpr double fineClasticGrainDensityKilogramsPerCubicMeter = 2'720.0;
inline constexpr double carbonateGrainDensityKilogramsPerCubicMeter = 2'710.0;
inline constexpr double evaporiteGrainDensityKilogramsPerCubicMeter = 2'160.0;
inline constexpr double surfaceIronGrainDensityKilogramsPerCubicMeter =
    thermodynamics::ironEquationOfState.referenceDensityKilogramsPerCubicMeter;
inline constexpr double poreFluidReferenceDensityKilogramsPerCubicMeter =
    thermodynamics::waterEquationOfState.referenceDensityKilogramsPerCubicMeter /
    (1.0 + thermodynamics::waterEquationOfState.meltingExpansionFraction);

// Exact stoichiometric CaCO3 = CaO + CO2 mass ratios (100.0869 / 44.0095 and 56.0774 / 44.0095; Morse & Mackenzie
// 1990).
inline constexpr double calciumCarbonateMolarMassKilogramsPerMole =
    atmosphereState::calciumCarbonateMolarMassKilogramsPerMole;
inline constexpr double calciumOxideMolarMassKilogramsPerMole = atmosphereState::calciumOxideMolarMassKilogramsPerMole;
inline constexpr double stoichiometricCarbonateMassPerCarbonDioxideMass =
    atmosphereState::stoichiometricCarbonateMassPerCarbonDioxideMass;
inline constexpr double stoichiometricCarbonateCationMassPerCarbonDioxideMass =
    atmosphereState::stoichiometricCarbonateCationMassPerCarbonDioxideMass;

// Sclater & Christie (1980) Table 1 initial depositional porosities phi_0 and compaction decay constants c [1/m],
// plus vesicular/fractured extrusive igneous porosity (0.06) and dense intrusive/plutonic basement (0.0).
inline constexpr float maximumStratigraphicPorosityFraction = 0.80F;
inline constexpr float intrusiveCrystallineInitialPorosityFraction = 0.0F;
inline constexpr float extrusiveIgneousInitialPorosityFraction = 0.06F;
inline constexpr float coarseClasticInitialPorosityFraction = 0.49F;
inline constexpr float fineClasticInitialPorosityFraction = 0.63F;
inline constexpr float carbonateInitialPorosityFraction = 0.45F;
inline constexpr float evaporiteInitialPorosityFraction = 0.05F;

inline constexpr double coarseClasticCompactionDecayPerMeter = 2.7e-4;
inline constexpr double fineClasticCompactionDecayPerMeter = 5.1e-4;
inline constexpr double carbonateCompactionDecayPerMeter = 5.5e-4;
inline constexpr double evaporiteCompactionDecayPerMeter = 1.5e-3;
inline constexpr double crystallineCompactionDecayPerMeter = 1.0e-3;
inline constexpr double compactionReferenceOverburdenDensityKilogramsPerCubicMeter = 2'500.0;
inline constexpr double compactionMechanicalRelaxationTimescaleSeconds = 1.0e4 * chronology::secondsPerJulianYear;
inline constexpr double maximumCementationPorosityReductionFraction = 0.85;

// Solid matrix & pore-fluid thermal conductivities [W/(m*K)] for Woodside & Messmer (1961) / Clauser & Huenges (1995)
// geometric-mean porous conductivity and Vosteen & Schellschmidt (2003) sedimentary temperature attenuation.
inline constexpr double maficMatrixThermalConductivityWattsPerMeterKelvin =
    thermodynamics::basaltEquationOfState.thermalConductivityWattsPerMeterKelvin;
inline constexpr double felsicMatrixThermalConductivityWattsPerMeterKelvin =
    thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin;
inline constexpr double surfaceIronMatrixThermalConductivityWattsPerMeterKelvin =
    thermodynamics::ironEquationOfState.thermalConductivityWattsPerMeterKelvin;
inline constexpr double coarseClasticMatrixThermalConductivityWattsPerMeterKelvin = 3.2;
inline constexpr double fineClasticMatrixThermalConductivityWattsPerMeterKelvin = 1.6;
inline constexpr double carbonateMatrixThermalConductivityWattsPerMeterKelvin = 2.6;
inline constexpr double evaporiteMatrixThermalConductivityWattsPerMeterKelvin = 5.0;
inline constexpr double liquidWaterPoreThermalConductivityWattsPerMeterKelvin = 0.60;
inline constexpr double dryPoreThermalConductivityWattsPerMeterKelvin = 0.05;
inline constexpr double sedimentaryThermalConductivityTemperatureCoefficientPerKelvin = 5.0e-4;
inline constexpr double minimumHorizonThermalConductivityWattsPerMeterKelvin = 0.25;

// Data-driven aqueous pore-fluid equilibrium solubility and validation bounds at 298.15 K, 1 bar from primary
// geochemical literature (docs/credits.md):
// - Slot 0 (Carbonate CaCO3(aq)): Plummer & Busenberg (1982, GCA 46:1011-1040, doi:10.1016/0016-7037(82)90056-4) and
//   Morse & Mackenzie (1990): ~140 mg/kg marine/soil porewater (pCO2 ~ 10^-2.5 bar); high-pCO2 diagenetic cap 5 g/kg.
// - Slot 1 (Silica SiO2(aq)): Rimstidt & Barnes (1980, GCA 44:1683-1700, doi:10.1016/0016-7037(80)90220-3): amorphous
//   silica saturation 1.93e-3 mol/kg = 116 mg/kg at 298.15 K; warm hydrothermal burial cap 5 g/kg (~300 C).
// - Slot 2 (Halite NaCl(aq)): Pitzer, Peiper & Busey (1984, JPCRD 13:1-102, doi:10.1063/1.555709): saturation 6.146
//   mol/kg H2O = 0.26427 solution mass fraction at 298.15 K; warm basinal brine cap 0.30.
struct ConstituentAqueousSolubilityRow {
    double equilibriumSolutionMassFractionAt298Kelvin = 0.0;
    double maximumPhysicalSolutionMassFraction = 0.0;
    double cementationReactivityWeight = 0.0;
};

inline constexpr std::size_t carbonateAqueousSoluteIndex = 0U;
inline constexpr std::size_t silicaAndIronAqueousSoluteIndex = 1U;
inline constexpr std::size_t haliteSaltsAqueousSoluteIndex = 2U;
inline constexpr std::size_t aqueousPoreSoluteSpeciesCount = 3U;

inline constexpr std::array<ConstituentAqueousSolubilityRow, aqueousPoreSoluteSpeciesCount> aqueousPoreSoluteTable{{
    {.equilibriumSolutionMassFractionAt298Kelvin = 1.40e-4,
     .maximumPhysicalSolutionMassFraction = 5.0e-3,
     .cementationReactivityWeight = 1.0},
    {.equilibriumSolutionMassFractionAt298Kelvin = 1.16e-4,
     .maximumPhysicalSolutionMassFraction = 5.0e-3,
     .cementationReactivityWeight = 1.0},
    {.equilibriumSolutionMassFractionAt298Kelvin = 0.26427,
     .maximumPhysicalSolutionMassFraction = 0.30,
     .cementationReactivityWeight = 0.25},
}};

inline constexpr double maximumTotalPoreSoluteSolutionMassFraction = 0.31;

// Minimum normal-precision pore-fluid areal mass [kg/m^2] retained in a stratigraphic horizon (~1e18 * DBL_MIN).
// Prevents IEEE-754 subnormal quantization from inflating dissolved solute mass fractions (e.g., 1*DBL_TRUE_MIN /
// 3*DBL_TRUE_MIN = 1/3 > 0.30) during repeated exponential dehydration, dewatering, excavation, or advection; any
// residual pore-fluid and solute trace below this floor is transferred conservatively to the outgoing flux.
inline constexpr double minimumNormalPoreFluidMassPerAreaKilogramsPerSquareMeter = 1.0e-290;

// Reactive cementation kinetics coupling Walderhaug (1996) burial/thermal diagenesis with Steefel & Lasaga (1994,
// Am. J. Sci. 294(5):529-592) pore-fluid solute saturation-ratio acceleration.
inline constexpr double reactiveSoluteCementationAccelerationGain = 2.5;
inline constexpr double cementationSoluteDepletionFraction = 0.65;

// Local horizon thermal/burial decarbonation (Harker & Tuttle 1956; Kerrick & Connolly 2001; Plank & Manning 2019)
// and supercritical/metamorphic pore-fluid dehydration bounds.
inline constexpr double localDecarbonationBaseTemperatureKelvin = 850.0;
inline constexpr double localDecarbonationPressureSlopeKelvinPerGigaPascal = 100.0;
inline constexpr double localDecarbonationMaximumPressureShiftKelvin = 200.0;
inline constexpr double localDecarbonationRampWidthKelvin = 250.0;
inline constexpr double localSolidThermalDecarbonationTimescaleSeconds = 1.0e5 * chronology::secondsPerJulianYear;
inline constexpr double localMoltenContactDecarbonationTimescaleSeconds = 1.0e4 * chronology::secondsPerJulianYear;
inline constexpr double localPoreFluidDehydrationLowerTemperatureKelvin =
    atmosphereState::waterCriticalPointTemperatureKelvin;
inline constexpr double localPoreFluidDehydrationUpperTemperatureKelvin = 850.0;
inline constexpr double localPoreFluidDehydrationTimescaleSeconds = 1.0e5 * chronology::secondsPerJulianYear;

// Minimum depositional thickness [m] required before opening a distinct new horizon on regime change (prevents tiny
// numerical dust traces from churning all 16 horizon slots while preserving real depositional formations).
inline constexpr double minimumDistinctHorizonOpeningThicknessMeters = 10.0;
inline constexpr double crystallineDominatedMaximumSedimentMassFraction = 0.05;
inline constexpr double unconformityAgeGapThresholdGigayears = 0.05;
inline constexpr float angularUnconformityDamageThreshold = 0.15F;

} // namespace derivean::simulation::columnStratigraphy
