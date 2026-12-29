#pragma once

#include "column-thermal/schema/CoupledColumnConductances.hpp"
#include "column-thermal/schema/ImplicitTwoNodeParameters.hpp"
#include "column-thermal/schema/ImplicitTwoNodeResult.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

namespace derivean::simulation::columnThermal::detail {

// Column- and substep-invariant thermal properties hoisted once across trial, midpoint-polish, and adaptive substeps.
struct PreparedImplicitTwoNodeContext {
    planetColumns::CrustPhaseProperties crustPhase{};
    double crustMeltingSpecificHeatJoulesPerKilogramKelvin = 0.0;
    double mantleSolidCapacityJoulesPerKelvin = 0.0;
    double mantleMeltingCapacityJoulesPerKelvin = 0.0;
    double mantleLatentEnergyTotalJoules = 0.0;
    double effectiveEmissivity = 0.94;
    double spaceFluxWattsPerSquareMeter = 0.0;
    double solidSurfaceConductanceWattsPerSquareMeterKelvin = 0.0;
    double solidMantleCrustConductanceWattsPerSquareMeterKelvin = 0.0;
    double lowerMantleAdiabatMultiplier = 1.0;
    double coreConductanceWattsPerKelvin = 0.0;
    double crustTurbulentConvectiveBasePrefactor = 0.0;
    double mantleTurbulentConvectiveBasePrefactor = 0.0;
    bool hasTurbulentPrefactors = false;
};

[[nodiscard]] double computeTurbulentMagmaConvectiveBasePrefactor(double thermalConductivityWattsPerMeterKelvin,
                                                                  double densityKilogramsPerCubicMeter,
                                                                  double specificHeatCapacityJoulesPerKilogramKelvin,
                                                                  double thermalExpansionCoefficientPerKelvin,
                                                                  double surfaceGravityMetersPerSecondSquared) noexcept;

[[nodiscard]] PreparedImplicitTwoNodeContext prepareImplicitTwoNodeContext(const ImplicitTwoNodeParameters& parameters,
                                                                           bool prepareTurbulentPrefactors) noexcept;

void ensureTurbulentConvectiveBasePrefactors(const ImplicitTwoNodeParameters& parameters,
                                             PreparedImplicitTwoNodeContext& contextInOut) noexcept;

[[nodiscard]] CoupledColumnConductances evaluateCoupledColumnThermalConductancesPrepared(
    const ImplicitTwoNodeParameters& parameters, PreparedImplicitTwoNodeContext& contextInOut, double crustMeltMobility,
    double mantleMeltMobility, double referenceCrustTemperatureKelvin, double referenceMantleTemperatureKelvin,
    double totalDownwellingFluxWattsPerSquareMeter) noexcept;

[[nodiscard]] CoupledColumnConductances evaluateCoupledColumnThermalConductances(
    const ImplicitTwoNodeParameters& parameters, double crustMeltMobility, double mantleMeltMobility,
    double referenceCrustTemperatureKelvin, double referenceMantleTemperatureKelvin,
    double crustSpecificHeatCapacityJoulesPerKilogramKelvin, double mantleSpecificHeatCapacityJoulesPerKilogramKelvin,
    double effectiveEmissivity, double totalDownwellingFluxWattsPerSquareMeter) noexcept;

[[nodiscard]] ImplicitTwoNodeResult solveImplicitTwoNodeFixedMobilityPrepared(
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double initialMantleTemperatureKelvin,
    double initialCrustTemperatureKelvin, double crustMeltMobility, double mantleMeltMobility,
    double referenceCrustTemperatureKelvin, double referenceMantleTemperatureKelvin,
    double initialGuessCrustTemperatureKelvin, const ImplicitTwoNodeParameters& parameters,
    PreparedImplicitTwoNodeContext& contextInOut) noexcept;

[[nodiscard]] ImplicitTwoNodeResult solveMidpointPolishedThermalSubstep(
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double startCrustMobility,
    double startMantleMobility, double startMantleLiquidFraction, double startCrustTemperatureKelvin,
    double startMantleTemperatureKelvin, const ImplicitTwoNodeResult& trialResult, double trialEndCrustMobility,
    const ImplicitTwoNodeParameters& parameters, PreparedImplicitTwoNodeContext& contextInOut) noexcept;

[[nodiscard]] ImplicitTwoNodeResult solveImplicitTwoNodeFixedMobility(
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double crustMeltMobility,
    double mantleMeltMobility, double referenceCrustTemperatureKelvin, double referenceMantleTemperatureKelvin,
    const ImplicitTwoNodeParameters& parameters) noexcept;

} // namespace derivean::simulation::columnThermal::detail
