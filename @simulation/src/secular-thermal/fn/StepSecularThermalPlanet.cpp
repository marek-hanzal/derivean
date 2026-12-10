// 451 lines. Cohesive canonical secular thermal and two-layer spherical mantle convection integrator
// coupling 4-isotope radiogenic decay, Gough (1981) solar evolution, implicit radiative skin balance,
// per-contact 2nd-law iron-core transfer, and conservative SCVT Boussinesq overturning transport.
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleConvectiveTransport.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/SolveCoupledCoreMantleTransfer.hpp"
#include "secular-thermal/fn/SolveImplicitSurfaceSkin.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
#include "secular-thermal/schema/ImplicitSurfaceSkinSolution.hpp"
#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::secularThermal {

namespace {

struct SubstepScratchBuffers {
    std::vector<double> upperMantleEnthalpies;
    std::vector<double> lowerMantleEnthalpies;
    std::vector<double> upperMantleTemperatures;
    std::vector<double> lowerMantleTemperatures;
    std::vector<double> lowerMeltFractions;
    std::vector<double> preCoreLowerTemperatures;
    std::vector<double> coreFluxes;
    std::vector<double> absorbedSolarFluxes;
    std::vector<double> startConvectionPotentials;
    std::vector<double> startDynamicViscosities;
    std::vector<ImplicitSurfaceSkinSolution> skinSolutions;
    MantleConvectionWorkspace convectionWorkspace{};

    explicit SubstepScratchBuffers(std::size_t cellCount)
        : upperMantleEnthalpies(cellCount, 0.0),
          lowerMantleEnthalpies(cellCount, 0.0),
          upperMantleTemperatures(cellCount, 0.0),
          lowerMantleTemperatures(cellCount, 0.0),
          lowerMeltFractions(cellCount, 0.0),
          preCoreLowerTemperatures(cellCount, 0.0),
          coreFluxes(cellCount, 0.0),
          absorbedSolarFluxes(cellCount, 0.0),
          startConvectionPotentials(cellCount, 0.0),
          startDynamicViscosities(cellCount, 0.0),
          skinSolutions(cellCount) {}
};

[[nodiscard]] bool validateStateAndTarget(
    const SecularThermalPlanetState& state,
    double targetElapsedSeconds
) noexcept {
    return state.grid != nullptr &&
        state.grid->totalSurfaceAreaSquareMeters > 0.0 &&
        std::isfinite(state.grid->planetRadiusMeters) &&
        state.grid->planetRadiusMeters >= minimumSupportedPlanetRadiusMeters &&
        std::isfinite(state.configuration.planetRadiusMeters) &&
        state.configuration.planetRadiusMeters >= minimumSupportedPlanetRadiusMeters &&
        std::abs(state.grid->planetRadiusMeters - state.configuration.planetRadiusMeters) <=
            1.0e-6 * state.configuration.planetRadiusMeters &&
        std::isfinite(state.configuration.surfaceGravityMetersPerSecondSquared) &&
        state.configuration.surfaceGravityMetersPerSecondSquared >= 0.0 &&
        state.cells.size() == state.grid->totalCellCount &&
        state.cellInsolationWeightFactors.size() == state.grid->totalCellCount &&
        std::isfinite(state.configuration.maximumSecularStepYears) &&
        state.configuration.maximumSecularStepYears > 0.0 &&
        std::isfinite(targetElapsedSeconds) &&
        targetElapsedSeconds >= state.elapsedSeconds;
}

[[nodiscard]] double selectCanonicalSubstepDurationSeconds(
    const SecularThermalPlanetState& state
) noexcept {
    const double secondsPerYear = chronology::secondsPerJulianYear;
    const double ageYears = state.elapsedSeconds / secondsPerYear;
    double limitSeconds = state.configuration.maximumSecularStepYears * secondsPerYear;

    if (ageYears < 1.0e8) {
        limitSeconds = std::min(limitSeconds, 1.0e6 * secondsPerYear);
    }

    // Physical cooling-rate bound: keep upper-mantle cooling <= 35 K per canonical substep.
    double maximumGeothermalFlux = 0.0;
    for (const auto& cell : state.cells) {
        maximumGeothermalFlux = std::max(maximumGeothermalFlux, cell.geothermalHeatFluxWattsPerSquareMeter);
    }
    if (maximumGeothermalFlux > 1.0) {
        const double upperMantleColumnHeatCapacity =
            upperMantleMassFraction *
            (mantleTotalMassKilograms / state.grid->totalSurfaceAreaSquareMeters) *
            mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
        constexpr double maximumMantleCoolingPerSubstepKelvin = 35.0;
        const double thermalStepSeconds =
            (maximumMantleCoolingPerSubstepKelvin * upperMantleColumnHeatCapacity) / maximumGeothermalFlux;
        limitSeconds = std::min(limitSeconds, std::max(thermalStepSeconds, 1.0));
    }

    // Macro convective overturning step bound (cell-level Courant & diffusion stability enforced internally).
    const double convectiveStepSeconds = computeConvectiveOverturningSubstepLimitSeconds(state);
    if (std::isfinite(convectiveStepSeconds) && convectiveStepSeconds > 0.0) {
        limitSeconds = std::min(limitSeconds, std::max(convectiveStepSeconds, 1.0));
    }

    return limitSeconds;
}

[[nodiscard]] bool executeConservativeSubstep(
    SecularThermalPlanetState& state,
    double stepDeltaSeconds,
    double exactEndElapsedSeconds,
    const astronomy::PlanetaryOrbitConfiguration& orbitConfiguration,
    const interior::PlanetInteriorConfiguration& interiorConfiguration,
    SubstepScratchBuffers& scratch
) {
    if (!std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0 ||
        !std::isfinite(exactEndElapsedSeconds) || exactEndElapsedSeconds <= state.elapsedSeconds) {
        return false;
    }

    const auto& grid = *state.grid;
    const std::size_t cellCount = state.cells.size();
    const double mantleColumnMass = mantleTotalMassKilograms / grid.totalSurfaceAreaSquareMeters;
    const double upperMantleColumnMass = upperMantleMassFraction * mantleColumnMass;
    const double lowerMantleColumnMass = lowerMantleMassFraction * mantleColumnMass;
    const double actualCoreToSurfaceAreaRatio = computeCoreToSurfaceAreaRatio(grid.totalSurfaceAreaSquareMeters);
    const double minimumUpperMantleEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(
        minimumPhysicalTemperatureKelvin, upperMantleColumnMass);

    const double totalRadiogenicEnergyPerSquareMeter = mantleColumnMass *
        interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
            interiorConfiguration, state.elapsedSeconds, stepDeltaSeconds);
    const double upperRadiogenicEnergyPerSquareMeter =
        upperMantleMassFraction * totalRadiogenicEnergyPerSquareMeter;
    const double lowerRadiogenicEnergyPerSquareMeter =
        totalRadiogenicEnergyPerSquareMeter - upperRadiogenicEnergyPerSquareMeter;

    const double midpointAgeSeconds = state.configuration.enableEvolvingSolarConstant
        ? (state.elapsedSeconds + 0.5 * stepDeltaSeconds)
        : 0.0;
    const double solarConstant =
        astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, midpointAgeSeconds).solarConstantWattsPerSquareMeter;

    // 1. Solve implicit radiative surface skin & upper-mantle geothermal heat flux for every cell.
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = state.cells[cellIndex];
        const double absorbedSolarFlux =
            (1.0 - bareSilicateBondAlbedo) * solarConstant * state.cellInsolationWeightFactors[cellIndex];
        const double availableUpperEnthalpy =
            cell.upperMantleColumnEnthalpyJoulesPerSquareMeter + upperRadiogenicEnergyPerSquareMeter;
        const double maximumAllowableGeothermalFlux =
            std::max(0.0, (availableUpperEnthalpy - minimumUpperMantleEnthalpy) / stepDeltaSeconds);

        const auto skinSolution = solveImplicitSurfaceSkinTemperatureKelvin(
            cell.surfaceTemperatureKelvin,
            cell.mantlePotentialTemperatureKelvin,
            cell.mantleMeltFraction,
            absorbedSolarFlux,
            maximumAllowableGeothermalFlux,
            stepDeltaSeconds
        );
        if (!skinSolution.converged) {
            return false;
        }
        scratch.absorbedSolarFluxes[cellIndex] = absorbedSolarFlux;
        scratch.skinSolutions[cellIndex] = skinSolution;
        scratch.upperMantleEnthalpies[cellIndex] =
            availableUpperEnthalpy - skinSolution.geothermalHeatFluxWattsPerSquareMeter * stepDeltaSeconds;
        scratch.lowerMantleEnthalpies[cellIndex] =
            cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter + lowerRadiogenicEnergyPerSquareMeter;
        scratch.upperMantleTemperatures[cellIndex] = cell.mantlePotentialTemperatureKelvin;
        scratch.lowerMantleTemperatures[cellIndex] = cell.lowerMantlePotentialTemperatureKelvin;
        scratch.preCoreLowerTemperatures[cellIndex] = cell.lowerMantlePotentialTemperatureKelvin;
        scratch.lowerMeltFractions[cellIndex] = computeMantleMeltFraction(cell.lowerMantlePotentialTemperatureKelvin);
        scratch.startConvectionPotentials[cellIndex] = cell.mantleConvectionPotentialPascals;
        scratch.startDynamicViscosities[cellIndex] = cell.mantleDynamicViscosityPascalSeconds;
    }

    // 2. Solve implicit per-contact 2nd-law coupled core-to-lower-mantle heat transfer.
    double stepCoreTransferredEnergyJoules = 0.0;
    if (state.configuration.enableCoreHeatFlux) {
        stepCoreTransferredEnergyJoules = solveCoupledCoreMantleTransferJoules(
            state.core.coreMantleBoundaryTemperatureKelvin,
            state.core.coreEnthalpyJoules,
            scratch.lowerMantleEnthalpies,
            scratch.lowerMeltFractions,
            grid.cellAreasSquareMeters,
            lowerMantleColumnMass,
            actualCoreToSurfaceAreaRatio,
            stepDeltaSeconds,
            scratch.preCoreLowerTemperatures,
            scratch.coreFluxes
        );
    } else {
        std::fill(scratch.coreFluxes.begin(), scratch.coreFluxes.end(), 0.0);
    }

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        scratch.lowerMantleEnthalpies[cellIndex] += scratch.coreFluxes[cellIndex] * stepDeltaSeconds;
    }

    // 3. Apply conservative 2-layer Boussinesq convection advection, lateral diffusion, and vertical mixing.
    if (!applyConservativeMantleTransport(
            grid,
            state.configuration,
            stepDeltaSeconds,
            state.rootMeanSquareMantleSpeedMetersPerSecond,
            upperMantleColumnMass,
            lowerMantleColumnMass,
            scratch.startConvectionPotentials,
            scratch.startDynamicViscosities,
            scratch.upperMantleEnthalpies,
            scratch.lowerMantleEnthalpies,
            scratch.upperMantleTemperatures,
            scratch.lowerMantleTemperatures,
            scratch.convectionWorkspace)) {
        return false;
    }

    // Validate all candidate step results atomically before mutating state.
    if (!std::isfinite(stepCoreTransferredEnergyJoules)) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(scratch.upperMantleEnthalpies[cellIndex]) ||
            !std::isfinite(scratch.lowerMantleEnthalpies[cellIndex]) ||
            !std::isfinite(scratch.upperMantleTemperatures[cellIndex]) ||
            !std::isfinite(scratch.lowerMantleTemperatures[cellIndex]) ||
            !std::isfinite(scratch.coreFluxes[cellIndex])) {
            return false;
        }
    }

    // 4. Commit cells, iron core, energy ledger, and updated buoyancy-driven convection velocity field.
    double stepRadiogenicEnergyJoules = 0.0;
    double stepSolarAbsorbedEnergyJoules = 0.0;
    double stepRadiatedEnergyJoules = 0.0;
    double stepMeltFractionAreaSum = 0.0;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = state.cells[cellIndex];
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double coreFlux = scratch.coreFluxes[cellIndex];
        const double absorbedSolarFlux = scratch.absorbedSolarFluxes[cellIndex];
        const auto& skinSolution = scratch.skinSolutions[cellIndex];

        const double nextUpperEnthalpy = scratch.upperMantleEnthalpies[cellIndex];
        const double nextLowerEnthalpy = scratch.lowerMantleEnthalpies[cellIndex];
        const double nextUpperTemperature = scratch.upperMantleTemperatures[cellIndex];
        const double nextLowerTemperature = scratch.lowerMantleTemperatures[cellIndex];
        const double nextMeltFraction = computeMantleMeltFraction(nextUpperTemperature);

        cell.upperMantleColumnEnthalpyJoulesPerSquareMeter = nextUpperEnthalpy;
        cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter = nextLowerEnthalpy;
        cell.mantleColumnEnthalpyJoulesPerSquareMeter = nextUpperEnthalpy + nextLowerEnthalpy;
        cell.mantlePotentialTemperatureKelvin = nextUpperTemperature;
        cell.lowerMantlePotentialTemperatureKelvin = nextLowerTemperature;
        cell.mantleMeltFraction = nextMeltFraction;
        cell.surfaceTemperatureKelvin = skinSolution.surfaceTemperatureKelvin;
        cell.geothermalHeatFluxWattsPerSquareMeter = skinSolution.geothermalHeatFluxWattsPerSquareMeter;
        cell.coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter = coreFlux;
        cell.absorbedSolarFluxWattsPerSquareMeter = absorbedSolarFlux;
        cell.outgoingLongwaveFluxWattsPerSquareMeter = skinSolution.outgoingLongwaveFluxWattsPerSquareMeter;
        cell.thermalLithosphereThicknessMeters = computeThermalLithosphereThicknessMeters(
            nextUpperTemperature, skinSolution.surfaceTemperatureKelvin, skinSolution.geothermalHeatFluxWattsPerSquareMeter);

        stepRadiogenicEnergyJoules += totalRadiogenicEnergyPerSquareMeter * cellArea;
        stepSolarAbsorbedEnergyJoules += absorbedSolarFlux * cellArea * stepDeltaSeconds;
        stepRadiatedEnergyJoules += skinSolution.outgoingLongwaveFluxWattsPerSquareMeter * cellArea * stepDeltaSeconds;
        stepMeltFractionAreaSum += nextMeltFraction * cellArea;
    }

    state.core.coreEnthalpyJoules -= stepCoreTransferredEnergyJoules;
    state.core.coreMantleBoundaryTemperatureKelvin =
        invertCoreTemperatureFromEnthalpyKelvin(state.core.coreEnthalpyJoules);
    state.core.innerCoreRadiusMeters = computeInnerCoreRadiusMeters(state.core.coreMantleBoundaryTemperatureKelvin);
    state.core.innerCoreMassKilograms = computeInnerCoreMassKilograms(state.core.coreMantleBoundaryTemperatureKelvin);

    state.ledger.cumulativeRadiogenicEnergyJoules += stepRadiogenicEnergyJoules;
    state.ledger.cumulativeSolarAbsorbedEnergyJoules += stepSolarAbsorbedEnergyJoules;
    state.ledger.cumulativeRadiatedEnergyJoules += stepRadiatedEnergyJoules;
    state.ledger.cumulativeCoreToMantleEnergyJoules += stepCoreTransferredEnergyJoules;
    state.elapsedSeconds = exactEndElapsedSeconds;
    ++state.completedSubstepCount;

    if (!solveMantleConvectionVelocityField(state, scratch.convectionWorkspace)) {
        return false;
    }

    state.meanMantleMeltFraction = stepMeltFractionAreaSum / grid.totalSurfaceAreaSquareMeters;
    state.isMagmaOceanLockedUp = state.meanMantleMeltFraction <= magmaOceanRheologicalLockupMeltFraction;
    const double elapsedYears = state.elapsedSeconds / chronology::secondsPerJulianYear;
    if (state.isMagmaOceanLockedUp && !state.magmaOceanLockupAgeYears.has_value()) {
        state.magmaOceanLockupAgeYears = elapsedYears;
    }
    if (state.core.innerCoreRadiusMeters > 0.0 && !state.innerCoreNucleationAgeYears.has_value()) {
        state.innerCoreNucleationAgeYears = elapsedYears;
    }
    return true;
}

} // namespace

bool advanceSecularThermalCanonicalSteps(
    SecularThermalPlanetState& canonicalState,
    double targetElapsedSeconds,
    std::stop_token cancellationToken
) {
    if (!validateStateAndTarget(canonicalState, targetElapsedSeconds)) {
        canonicalState.lastAdvanceSucceeded = false;
        return false;
    }
    if (targetElapsedSeconds == canonicalState.elapsedSeconds) {
        summarizeSecularThermalPlanet(canonicalState, false);
        canonicalState.lastAdvanceSucceeded = true;
        return true;
    }

    const auto orbitConfiguration = astronomy::makePostImpactOrbitConfiguration();
    auto interiorConfiguration = canonicalState.configuration.interiorConfiguration;
    interiorConfiguration.enableRadiogenicDecay = canonicalState.configuration.enableRadiogenicHeating;
    SubstepScratchBuffers scratch(canonicalState.cells.size());

    while (canonicalState.elapsedSeconds < targetElapsedSeconds) {
        if (cancellationToken.stop_requested()) {
            summarizeSecularThermalPlanet(canonicalState, false);
            canonicalState.lastAdvanceSucceeded = false;
            return false;
        }
        double candidateStepSeconds = selectCanonicalSubstepDurationSeconds(canonicalState);
        double nextElapsed = canonicalState.elapsedSeconds + candidateStepSeconds;
        if (nextElapsed <= canonicalState.elapsedSeconds) {
            summarizeSecularThermalPlanet(canonicalState, false);
            canonicalState.lastAdvanceSucceeded = false;
            return false;
        }
        if (nextElapsed > targetElapsedSeconds) break;

        // Deterministic substep halving fallback when advection subcycle budget or solver tolerance rejects a step.
        bool stepSucceeded = false;
        for (int halvingAttempt = 0; halvingAttempt <= 8; ++halvingAttempt) {
            if (executeConservativeSubstep(canonicalState, candidateStepSeconds, nextElapsed,
                    orbitConfiguration, interiorConfiguration, scratch)) {
                stepSucceeded = true;
                break;
            }
            candidateStepSeconds *= 0.5;
            nextElapsed = canonicalState.elapsedSeconds + candidateStepSeconds;
            if (candidateStepSeconds <= 0.0 || nextElapsed <= canonicalState.elapsedSeconds) {
                break;
            }
        }
        if (!stepSucceeded) {
            summarizeSecularThermalPlanet(canonicalState, false);
            canonicalState.lastAdvanceSucceeded = false;
            return false;
        }
    }
    summarizeSecularThermalPlanet(canonicalState, false);
    canonicalState.lastAdvanceSucceeded = true;
    return true;
}

bool advanceSecularThermalPlanet(
    SecularThermalPlanetState& state,
    double targetElapsedSeconds,
    std::stop_token cancellationToken
) {
    if (!advanceSecularThermalCanonicalSteps(state, targetElapsedSeconds, cancellationToken)) return false;
    const double remainingSeconds = targetElapsedSeconds - state.elapsedSeconds;
    if (remainingSeconds > 0.0) {
        if (cancellationToken.stop_requested()) {
            state.lastAdvanceSucceeded = false;
            return false;
        }
        const auto orbitConfiguration = astronomy::makePostImpactOrbitConfiguration();
        auto interiorConfiguration = state.configuration.interiorConfiguration;
        interiorConfiguration.enableRadiogenicDecay = state.configuration.enableRadiogenicHeating;
        SubstepScratchBuffers scratch(state.cells.size());

        // Advance final remainder with deterministic halving fallback if a direct remainder hits subcycle budgets.
        double remainingToTarget = remainingSeconds;
        int halvingSplitsRemaining = 8;
        while (remainingToTarget > 0.0) {
            if (cancellationToken.stop_requested()) {
                summarizeSecularThermalPlanet(state, false);
                state.lastAdvanceSucceeded = false;
                return false;
            }
            const double candidateStep = remainingToTarget;
            const double nextElapsed =
                (candidateStep == (targetElapsedSeconds - state.elapsedSeconds))
                    ? targetElapsedSeconds
                    : (state.elapsedSeconds + candidateStep);
            if (executeConservativeSubstep(state, candidateStep, nextElapsed,
                    orbitConfiguration, interiorConfiguration, scratch)) {
                remainingToTarget = targetElapsedSeconds - state.elapsedSeconds;
                continue;
            }
            if (halvingSplitsRemaining <= 0) {
                summarizeSecularThermalPlanet(state, false);
                state.lastAdvanceSucceeded = false;
                return false;
            }
            remainingToTarget *= 0.5;
            --halvingSplitsRemaining;
            if (remainingToTarget <= 0.0 || (state.elapsedSeconds + remainingToTarget) <= state.elapsedSeconds) {
                summarizeSecularThermalPlanet(state, false);
                state.lastAdvanceSucceeded = false;
                return false;
            }
        }
        summarizeSecularThermalPlanet(state, false);
    }
    state.lastAdvanceSucceeded = (state.elapsedSeconds == targetElapsedSeconds);
    return state.lastAdvanceSucceeded;
}

bool sampleSecularThermalPlanetAtTarget(
    const SecularThermalPlanetState& canonicalState,
    double targetElapsedSeconds,
    SecularThermalPlanetState& sampledStateOut,
    std::stop_token cancellationToken
) {
    if (!validateStateAndTarget(canonicalState, targetElapsedSeconds)) return false;
    sampledStateOut = canonicalState;
    return advanceSecularThermalPlanet(sampledStateOut, targetElapsedSeconds, cancellationToken);
}

SecularThermalPlanetState evaluateSecularThermalPlanetAtAge(
    const SecularThermalConfiguration& configuration,
    double targetElapsedSeconds,
    std::shared_ptr<const sphere::VoronoiSphereGrid> grid
) {
    SecularThermalPlanetState state = initializeSecularThermalPlanet(configuration, std::move(grid));
    if (!state.lastAdvanceSucceeded) {
        return state;
    }
    state.lastAdvanceSucceeded = advanceSecularThermalPlanet(state, targetElapsedSeconds);
    return state;
}

} // namespace derivean::simulation::secularThermal
