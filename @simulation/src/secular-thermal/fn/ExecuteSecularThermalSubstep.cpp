#include "secular-thermal/fn/ExecuteSecularThermalSubstep.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"
#include "crust-evolution/fn/EvaluateCrustBoundaries.hpp"
#include "crust-evolution/schema/MantleCrustThermalCoupling.hpp"
#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planetary-isostasy/fn/AdvancePlanetaryIsostasy.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleConvectiveTransport.hpp"
#include "secular-thermal/fn/ApplySecularVerticalColumnStep.hpp"
#include "secular-thermal/fn/AssembleCandidateThermalCells.hpp"
#include "secular-thermal/fn/CouplePlateAndCrustForcings.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/SolveCoupledCoreMantleTransfer.hpp"
#include "secular-thermal/fn/UpdateSecularEnergyLedger.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {

bool executeSecularThermalSubstep(SecularThermalPlanetState& state, double stepDeltaSeconds,
                                  double exactEndElapsedSeconds,
                                  const astronomy::PlanetaryOrbitConfiguration& orbitConfiguration,
                                  const interior::PlanetInteriorConfiguration& interiorConfiguration,
                                  SecularThermalSubstepWorkspace& scratch) {
    if (!std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0 || !std::isfinite(exactEndElapsedSeconds) ||
        !std::isfinite(state.elapsedSeconds) || !(exactEndElapsedSeconds > state.elapsedSeconds) ||
        !std::isfinite(state.configuration.surfaceGravityMetersPerSecondSquared) ||
        state.configuration.surfaceGravityMetersPerSecondSquared < 0.0) {
        return false;
    }

    const auto& grid = *state.grid;
    const std::size_t cellCount = state.cells.size();
    const double mantleColumnMass = mantleTotalMassKilograms / grid.totalSurfaceAreaSquareMeters;
    const double baseUpperMantleColumnMass = upperMantleMassFraction * mantleColumnMass;
    const double lowerMantleColumnMass = lowerMantleMassFraction * mantleColumnMass;
    const double actualCoreToSurfaceAreaRatio = computeCoreToSurfaceAreaRatio(grid.totalSurfaceAreaSquareMeters);

    const double intervalRadiogenicSpecificEnergy = interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
        interiorConfiguration, state.elapsedSeconds, stepDeltaSeconds);
    const double endInstantaneousRadiogenicPower =
        interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(interiorConfiguration, exactEndElapsedSeconds);

    const double midpointAgeSeconds =
        state.configuration.enableEvolvingSolarConstant ? (state.elapsedSeconds + 0.5 * stepDeltaSeconds) : 0.0;
    const double solarConstant =
        astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, midpointAgeSeconds).solarConstantWattsPerSquareMeter;

    // 1. Stage candidate crust & solve 3-node implicit vertical thermal balance (Upper Mantle <-> Crust <-> Skin).
    if (!applySecularVerticalColumnStep(state, baseUpperMantleColumnMass, intervalRadiogenicSpecificEnergy,
                                        endInstantaneousRadiogenicPower, solarConstant, stepDeltaSeconds, scratch)) {
        return false;
    }

    // 2. Solve implicit per-contact bidirectional 2nd-law coupled core-to-lower-mantle heat transfer.
    double stepCoreTransferredEnergyJoules = 0.0;
    if (state.configuration.enableCoreHeatFlux) {
        if (!std::isfinite(
                computeMantleAdiabaticBaseTemperatureRatio(state.configuration.surfaceGravityMetersPerSecondSquared))) {
            return false;
        }
        stepCoreTransferredEnergyJoules = solveCoupledCoreMantleTransferJoules(
            state.core.coreMantleBoundaryTemperatureKelvin, state.core.coreEnthalpyJoules,
            scratch.lowerMantleEnthalpies, scratch.lowerMeltFractions, grid.cellAreasSquareMeters,
            lowerMantleColumnMass, actualCoreToSurfaceAreaRatio, stepDeltaSeconds, scratch.preCoreLowerTemperatures,
            scratch.coreFluxes, state.configuration.surfaceGravityMetersPerSecondSquared);
    } else {
        std::fill(scratch.coreFluxes.begin(), scratch.coreFluxes.end(), 0.0);
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        scratch.lowerMantleEnthalpies[cellIndex] += scratch.coreFluxes[cellIndex] * stepDeltaSeconds;
    }

    // 3. Apply conservative variable-mass 2-layer Boussinesq convection advection, diffusion, and vertical mixing
    //    for both silicate enthalpy and radiogenic HPE inventory.
    if (!applyConservativeMantleTransport(
            grid, state.configuration, stepDeltaSeconds, state.rootMeanSquareMantleSpeedMetersPerSecond,
            scratch.upperMantleColumnMasses, baseUpperMantleColumnMass, lowerMantleColumnMass,
            scratch.startConvectionPotentials, scratch.startDynamicViscosities, scratch.upperMantleEnthalpies,
            scratch.lowerMantleEnthalpies, scratch.upperMantleTemperatures, scratch.lowerMantleTemperatures,
            scratch.convectionWorkspace, scratch.upperMantleRadiogenicMasses, scratch.lowerMantleRadiogenicMasses)) {
        return false;
    }

    // 4. Validate core scalars, solve candidate convection potential, and reconstruct velocities & pre-crust cells.
    if (!std::isfinite(stepCoreTransferredEnergyJoules)) {
        return false;
    }
    const double nextCoreEnthalpyJoules = state.core.coreEnthalpyJoules - stepCoreTransferredEnergyJoules;
    const double nextCoreTemperatureKelvin = invertCoreTemperatureFromEnthalpyKelvin(nextCoreEnthalpyJoules);
    const double nextInnerCoreRadiusMeters = computeInnerCoreRadiusMeters(nextCoreTemperatureKelvin);
    const double nextInnerCoreMassKilograms = computeInnerCoreMassKilograms(nextCoreTemperatureKelvin);
    if (!std::isfinite(nextCoreEnthalpyJoules) || !std::isfinite(nextCoreTemperatureKelvin) ||
        !std::isfinite(nextInnerCoreRadiusMeters) || !std::isfinite(nextInnerCoreMassKilograms)) {
        return false;
    }
    double preCrustMeanTemperature = 0.0;
    if (!populatePreCrustCandidateThermalCells(state, scratch, preCrustMeanTemperature)) {
        return false;
    }

    bool hasActiveConvectionFlow = false;
    if (!evaluateCandidateMantleConvectionPotential(grid, state.configuration, scratch.upperMantleTemperatures,
                                                    scratch.lowerMantleTemperatures, scratch.startConvectionPotentials,
                                                    scratch.convectionWorkspace, hasActiveConvectionFlow)) {
        return false;
    }
    double nextRootMeanSquareMantleSpeed = 0.0;
    double nextMaximumMantleSpeed = 0.0;
    reconstructMantleConvectionVelocityField(grid, scratch.convectionWorkspace, hasActiveConvectionFlow,
                                             scratch.candidateCells, nextRootMeanSquareMantleSpeed,
                                             nextMaximumMantleSpeed);

    // 5. Advance tectonic plates, couple same-segmentation crust forcings, and advance unified 3-layer crustal
    //    evolution exchanging conserved mass, enthalpy, and radiogenic HPE with candidate upper mantle.
    //    Every cell/edge is governed strictly by its own local thermal & mechanical state (no global lockup switch).
    const double nextElapsedYears = exactEndElapsedSeconds / chronology::secondsPerJulianYear;
    const bool enableCrust = state.configuration.enableTectonicPlates && state.configuration.enableCrustEvolution;
    scratch.candidateTectonicPlates = state.tectonicPlates;
    if (!std::isfinite(nextRootMeanSquareMantleSpeed) || !std::isfinite(nextMaximumMantleSpeed) ||
        !advanceCoupledPlatesAndCrustForcings(
            grid, preCrustMeanTemperature, state.configuration.surfaceGravityMetersPerSecondSquared,
            state.configuration.enableTectonicPlates, enableCrust, stepDeltaSeconds, nextElapsedYears, scratch)) {
        return false;
    }
    crustEvolution::MantleCrustThermalCoupling thermalCoupling{
        .lowerMantleColumnMassKilogramsPerSquareMeter = lowerMantleColumnMass,
        .instantaneousRadiogenicPowerWattsPerKilogram = endInstantaneousRadiogenicPower,
        .upperMantleColumnMassesKilogramsPerSquareMeter = scratch.upperMantleColumnMasses,
        .upperMantleEnthalpiesJoulesPerSquareMeter = scratch.upperMantleEnthalpies,
        .upperMantleRadiogenicMassesPerSquareMeter = scratch.upperMantleRadiogenicMasses,
        .lowerMantleRadiogenicMassesPerSquareMeter = scratch.lowerMantleRadiogenicMasses,
    };
    if (!crustEvolution::advanceCrustEvolutionPlanetState(
            grid, scratch.candidateCells, scratch.candidateTectonicPlates, preCrustMeanTemperature,
            state.configuration.surfaceGravityMetersPerSecondSquared, enableCrust, stepDeltaSeconds,
            exactEndElapsedSeconds, scratch.candidateCrust, &thermalCoupling, &scratch.crustSubcycleWorkspace)) {
        return false;
    }

    // 6. Re-invert post-crust-exchange upper-mantle temperatures, refresh convection velocities & viscosities so
    //    committed velocities/potentials/viscosities/masses are mutually consistent, and validate the 5-reservoir
    //    ledger.
    CandidateThermalAggregation aggregation{};
    if (!finalizeCandidateThermalCellsAndEnergy(state, stepDeltaSeconds, scratch, aggregation)) {
        return false;
    }
    const double inverseTotalArea = 1.0 / grid.totalSurfaceAreaSquareMeters;
    const double nextMeanMeltFraction = aggregation.stepMeltFractionAreaSum * inverseTotalArea;
    const double nextMeanMantleTemperature = aggregation.stepUpperMantleTemperatureAreaSum * inverseTotalArea;
    const double nextMeanCrustTemperature =
        aggregation.stepSolidCrustAreaSum > 0.0
            ? (aggregation.stepSolidCrustTemperatureAreaSum / aggregation.stepSolidCrustAreaSum)
            : 0.0;
    const bool hadActiveCrustExchange =
        scratch.candidateCrust.meanCrustThicknessMeters > 0.0 || state.crust.meanCrustThicknessMeters > 0.0;
    if (enableCrust && hadActiveCrustExchange) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            scratch.startConvectionPotentials[cellIndex] =
                scratch.candidateCells[cellIndex].mantleConvectionPotentialPascals;
        }
        if (!evaluateCandidateMantleConvectionPotential(
                grid, state.configuration, scratch.upperMantleTemperatures, scratch.lowerMantleTemperatures,
                scratch.startConvectionPotentials, scratch.convectionWorkspace, hasActiveConvectionFlow)) {
            return false;
        }
        reconstructMantleConvectionVelocityField(grid, scratch.convectionWorkspace, hasActiveConvectionFlow,
                                                 scratch.candidateCells, nextRootMeanSquareMantleSpeed,
                                                 nextMaximumMantleSpeed);
        if (!std::isfinite(nextRootMeanSquareMantleSpeed) || !std::isfinite(nextMaximumMantleSpeed)) {
            return false;
        }
        if (aggregation.solidLithosphereMaskChanged) {
            restoreCommittedPlateIdentityBeforePostCrustResynchronization(state.tectonicPlates,
                                                                          scratch.candidateTectonicPlates);
            if (!advanceCoupledPlatesAndCrustForcings(
                    grid, nextMeanMantleTemperature, state.configuration.surfaceGravityMetersPerSecondSquared,
                    state.configuration.enableTectonicPlates, true, 0.0, nextElapsedYears, scratch)) {
                return false;
            }
        }
        // Refresh committed crust boundary diagnostics against post-exchange temperatures & synchronized plates.
        crustEvolution::evaluateCrustBoundaryRolesAndSlabPull(
            grid, scratch.candidateCells, scratch.candidateTectonicPlates,
            state.configuration.surfaceGravityMetersPerSecondSquared, true, scratch.candidateCrust);
    }
    const bool nextIsMagmaOceanLockedUp = isPlanetarySurfaceLockedUp(
        nextMeanMeltFraction, scratch.candidateCrust.meanCrustThicknessMeters, nextMeanCrustTemperature);
    scratch.candidateIsostasy = state.isostasy;
    if (!planetaryIsostasy::advancePlanetaryIsostasyPlanetState(
            grid, scratch.candidateCells, scratch.candidateTectonicPlates.cells, scratch.candidateCrust,
            nextMeanMantleTemperature, state.configuration.surfaceGravityMetersPerSecondSquared,
            state.configuration.enableMantleConvection, state.configuration.enablePlanetaryIsostasy, stepDeltaSeconds,
            scratch.candidateIsostasy)) {
        return false;
    }

    const double stepStoredEnergyChangeJoules =
        aggregation.stepMantleAndSkinEnergyChangeJoules + (nextCoreEnthalpyJoules - state.core.coreEnthalpyJoules);
    const double candidateTotalStoredEnergyJoules =
        aggregation.candidateMantleAndSkinEnergyJoules + nextCoreEnthalpyJoules;
    SecularThermalEnergyLedger nextLedger{};
    if (!tryAdvanceSecularSubstepLedger(state.ledger, candidateTotalStoredEnergyJoules, stepStoredEnergyChangeJoules,
                                        aggregation.stepRadiogenicEnergyJoules,
                                        aggregation.stepSolarAbsorbedEnergyJoules, aggregation.stepRadiatedEnergyJoules,
                                        stepCoreTransferredEnergyJoules, nextLedger) ||
        !nextLedger.allSubstepsWithinEnergyTolerance || !nextLedger.energyBalanceWithinTolerance) {
        return false;
    }

    // 7. Non-failing atomic commit of validated thermal, core, ledger, convection, tectonic, crust, and isostasy state.
    state.cells.swap(scratch.candidateCells);
    std::swap(state.tectonicPlates, scratch.candidateTectonicPlates);
    std::swap(state.crust, scratch.candidateCrust);
    std::swap(state.isostasy, scratch.candidateIsostasy);
    state.core.coreEnthalpyJoules = nextCoreEnthalpyJoules;
    state.core.coreMantleBoundaryTemperatureKelvin = nextCoreTemperatureKelvin;
    state.core.innerCoreRadiusMeters = nextInnerCoreRadiusMeters;
    state.core.innerCoreMassKilograms = nextInnerCoreMassKilograms;
    state.ledger = nextLedger;
    state.elapsedSeconds = exactEndElapsedSeconds;
    ++state.completedSubstepCount;
    state.rootMeanSquareMantleSpeedMetersPerSecond = nextRootMeanSquareMantleSpeed;
    state.maximumMantleSpeedMetersPerSecond = nextMaximumMantleSpeed;
    if (!hasActiveConvectionFlow) {
        state.maximumMantleUpwellingVelocityMetersPerSecond = 0.0;
        state.maximumMantleDownwellingVelocityMetersPerSecond = 0.0;
        state.upwellingAreaFraction = 0.0;
        state.activePlumeCount = 0U;
    }
    state.meanMantleMeltFraction = nextMeanMeltFraction;
    state.meanMantlePotentialTemperatureKelvin = nextMeanMantleTemperature;
    state.meanCrustTemperatureKelvin = nextMeanCrustTemperature;
    state.isMagmaOceanLockedUp = nextIsMagmaOceanLockedUp;
    if (state.isMagmaOceanLockedUp && !state.magmaOceanLockupAgeYears) {
        state.magmaOceanLockupAgeYears = nextElapsedYears;
    }
    if (state.core.innerCoreRadiusMeters > 0.0 && !state.innerCoreNucleationAgeYears) {
        state.innerCoreNucleationAgeYears = nextElapsedYears;
    }
    return true;
}

} // namespace derivean::simulation::secularThermal
