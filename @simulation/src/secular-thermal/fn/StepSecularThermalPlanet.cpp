// 306 lines. Cohesive canonical secular thermal time integrator coupling 4-isotope radiogenic decay,
// Gough (1981) solar evolution, implicit radiative skin balance, and per-contact 2nd-law iron-core transfer.
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/SolveCoupledCoreMantleTransfer.hpp"
#include "secular-thermal/fn/SolveImplicitSurfaceSkin.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
#include "secular-thermal/schema/ImplicitSurfaceSkinSolution.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::secularThermal {

namespace {

struct SubstepScratchBuffers {
    std::vector<double> preCoreMantleEnthalpies;
    std::vector<double> cellMeltFractions;
    std::vector<double> preCoreTemperatures;
    std::vector<double> coreFluxes;
    std::vector<double> absorbedSolarFluxes;
    std::vector<ImplicitSurfaceSkinSolution> skinSolutions;

    explicit SubstepScratchBuffers(std::size_t cellCount)
        : preCoreMantleEnthalpies(cellCount, 0.0),
          cellMeltFractions(cellCount, 0.0),
          preCoreTemperatures(cellCount, 0.0),
          coreFluxes(cellCount, 0.0),
          absorbedSolarFluxes(cellCount, 0.0),
          skinSolutions(cellCount) {}
};

[[nodiscard]] bool validateStateAndTarget(
    const SecularThermalPlanetState& state,
    double targetElapsedSeconds
) noexcept {
    return state.grid != nullptr &&
        state.grid->totalSurfaceAreaSquareMeters > 0.0 &&
        state.cells.size() == state.grid->totalCellCount &&
        state.cellInsolationWeightFactors.size() == state.grid->totalCellCount &&
        std::isfinite(state.configuration.maximumSecularStepYears) &&
        state.configuration.maximumSecularStepYears > 0.0 &&
        std::isfinite(targetElapsedSeconds) &&
        targetElapsedSeconds >= state.elapsedSeconds;
}

[[nodiscard]] double selectCanonicalSubstepDurationSeconds(const SecularThermalPlanetState& state) noexcept {
    const double secondsPerYear = chronology::secondsPerJulianYear;
    const double ageYears = state.elapsedSeconds / secondsPerYear;
    double limitSeconds = state.configuration.maximumSecularStepYears * secondsPerYear;

    if (ageYears < 1.0e8) {
        limitSeconds = std::min(limitSeconds, 1.0e6 * secondsPerYear);
    }

    // Physical cooling-rate bound: keep mantle cooling <= 35 K per canonical substep (geothermal flux
    // decreases as mantle cools, so start-of-step peak flux is an upper bound on actual step cooling).
    double maximumGeothermalFlux = 0.0;
    for (const auto& cell : state.cells) {
        maximumGeothermalFlux = std::max(maximumGeothermalFlux, cell.geothermalHeatFluxWattsPerSquareMeter);
    }
    if (maximumGeothermalFlux > 1.0) {
        const double mantleColumnHeatCapacity =
            (mantleTotalMassKilograms / state.grid->totalSurfaceAreaSquareMeters) *
            mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
        constexpr double maximumMantleCoolingPerSubstepKelvin = 35.0;
        const double thermalStepSeconds =
            (maximumMantleCoolingPerSubstepKelvin * mantleColumnHeatCapacity) / maximumGeothermalFlux;
        limitSeconds = std::min(limitSeconds, std::max(thermalStepSeconds, 1.0));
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
) noexcept {
    if (!std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0 ||
        !std::isfinite(exactEndElapsedSeconds) || exactEndElapsedSeconds <= state.elapsedSeconds) {
        return false;
    }

    const auto& grid = *state.grid;
    const std::size_t cellCount = state.cells.size();
    const double mantleColumnMass = mantleTotalMassKilograms / grid.totalSurfaceAreaSquareMeters;
    const double actualCoreToSurfaceAreaRatio = computeCoreToSurfaceAreaRatio(grid.totalSurfaceAreaSquareMeters);
    const double minimumMantleEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(
        minimumPhysicalTemperatureKelvin, mantleColumnMass);

    const double radiogenicEnergyPerSquareMeter = mantleColumnMass *
        interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
            interiorConfiguration, state.elapsedSeconds, stepDeltaSeconds);

    const double midpointAgeSeconds = state.configuration.enableEvolvingSolarConstant
        ? (state.elapsedSeconds + 0.5 * stepDeltaSeconds)
        : 0.0;
    const double solarConstant =
        astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, midpointAgeSeconds).solarConstantWattsPerSquareMeter;

    // 1. Solve implicit radiative surface skin & geothermal flux for every cell.
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = state.cells[cellIndex];
        const double absorbedSolarFlux =
            (1.0 - bareSilicateBondAlbedo) * solarConstant * state.cellInsolationWeightFactors[cellIndex];
        const double availableEnthalpyBeforeCore =
            cell.mantleColumnEnthalpyJoulesPerSquareMeter + radiogenicEnergyPerSquareMeter;
        const double maximumAllowableGeothermalFlux =
            std::max(0.0, (availableEnthalpyBeforeCore - minimumMantleEnthalpy) / stepDeltaSeconds);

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
        scratch.cellMeltFractions[cellIndex] = cell.mantleMeltFraction;
        scratch.preCoreMantleEnthalpies[cellIndex] =
            availableEnthalpyBeforeCore - skinSolution.geothermalHeatFluxWattsPerSquareMeter * stepDeltaSeconds;
    }

    // 2. Solve implicit per-contact 2nd-law coupled core-mantle transfer.
    double stepCoreTransferredEnergyJoules = 0.0;
    if (state.configuration.enableCoreHeatFlux) {
        stepCoreTransferredEnergyJoules = solveCoupledCoreMantleTransferJoules(
            state.core.coreMantleBoundaryTemperatureKelvin,
            state.core.coreEnthalpyJoules,
            scratch.preCoreMantleEnthalpies,
            scratch.cellMeltFractions,
            grid.cellAreasSquareMeters,
            mantleColumnMass,
            actualCoreToSurfaceAreaRatio,
            stepDeltaSeconds,
            scratch.preCoreTemperatures,
            scratch.coreFluxes
        );
    } else {
        std::fill(scratch.coreFluxes.begin(), scratch.coreFluxes.end(), 0.0);
    }

    // 3. Commit cells, iron core, and energy ledger atomically using genuine physical fluxes.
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

        const double nextMantleEnthalpy = scratch.preCoreMantleEnthalpies[cellIndex] + coreFlux * stepDeltaSeconds;
        const double nextMantleTemperature = invertMantleTemperatureFromEnthalpyKelvin(
            nextMantleEnthalpy, mantleColumnMass, cell.mantlePotentialTemperatureKelvin);
        const double nextMeltFraction = computeMantleMeltFraction(nextMantleTemperature);

        cell.mantleColumnEnthalpyJoulesPerSquareMeter = nextMantleEnthalpy;
        cell.mantlePotentialTemperatureKelvin = nextMantleTemperature;
        cell.mantleMeltFraction = nextMeltFraction;
        cell.surfaceTemperatureKelvin = skinSolution.surfaceTemperatureKelvin;
        cell.geothermalHeatFluxWattsPerSquareMeter = skinSolution.geothermalHeatFluxWattsPerSquareMeter;
        cell.coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter = coreFlux;
        cell.absorbedSolarFluxWattsPerSquareMeter = absorbedSolarFlux;
        cell.outgoingLongwaveFluxWattsPerSquareMeter = skinSolution.outgoingLongwaveFluxWattsPerSquareMeter;
        cell.thermalLithosphereThicknessMeters = computeThermalLithosphereThicknessMeters(
            nextMantleTemperature, skinSolution.surfaceTemperatureKelvin, skinSolution.geothermalHeatFluxWattsPerSquareMeter);

        stepRadiogenicEnergyJoules += radiogenicEnergyPerSquareMeter * cellArea;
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
    if (!validateStateAndTarget(canonicalState, targetElapsedSeconds)) return false;
    if (targetElapsedSeconds == canonicalState.elapsedSeconds) {
        summarizeSecularThermalPlanet(canonicalState, false);
        return true;
    }

    const auto orbitConfiguration = astronomy::makePostImpactOrbitConfiguration();
    auto interiorConfiguration = canonicalState.configuration.interiorConfiguration;
    interiorConfiguration.enableRadiogenicDecay = canonicalState.configuration.enableRadiogenicHeating;
    SubstepScratchBuffers scratch(canonicalState.cells.size());

    while (canonicalState.elapsedSeconds < targetElapsedSeconds) {
        if (cancellationToken.stop_requested()) {
            summarizeSecularThermalPlanet(canonicalState, false);
            return false;
        }
        const double canonicalStepSeconds = selectCanonicalSubstepDurationSeconds(canonicalState);
        const double nextElapsed = canonicalState.elapsedSeconds + canonicalStepSeconds;
        if (nextElapsed <= canonicalState.elapsedSeconds) {
            summarizeSecularThermalPlanet(canonicalState, false);
            return false;
        }
        if (nextElapsed > targetElapsedSeconds) break;
        if (!executeConservativeSubstep(canonicalState, canonicalStepSeconds, nextElapsed,
                orbitConfiguration, interiorConfiguration, scratch)) {
            summarizeSecularThermalPlanet(canonicalState, false);
            return false;
        }
    }
    summarizeSecularThermalPlanet(canonicalState, false);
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
        if (cancellationToken.stop_requested()) return false;
        const auto orbitConfiguration = astronomy::makePostImpactOrbitConfiguration();
        auto interiorConfiguration = state.configuration.interiorConfiguration;
        interiorConfiguration.enableRadiogenicDecay = state.configuration.enableRadiogenicHeating;
        SubstepScratchBuffers scratch(state.cells.size());
        if (!executeConservativeSubstep(state, remainingSeconds, targetElapsedSeconds,
                orbitConfiguration, interiorConfiguration, scratch)) {
            summarizeSecularThermalPlanet(state, false);
            return false;
        }
        summarizeSecularThermalPlanet(state, false);
    }
    return state.elapsedSeconds == targetElapsedSeconds;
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
    static_cast<void>(advanceSecularThermalPlanet(state, std::max(0.0, targetElapsedSeconds)));
    return state;
}

} // namespace derivean::simulation::secularThermal
