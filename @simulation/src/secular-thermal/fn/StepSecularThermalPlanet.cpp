#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"

#include "crust-evolution/fn/UpdateCrustMassLedger.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleConvectiveTransport.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/ExecuteSecularThermalSubstep.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
#include "secular-thermal/schema/SecularThermalSubstepWorkspace.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::simulation::secularThermal {

namespace {

[[nodiscard]] bool validateStateAndTarget(const SecularThermalPlanetState& state,
                                          double targetElapsedSeconds) noexcept {
    return state.grid != nullptr && state.grid->totalSurfaceAreaSquareMeters > 0.0 &&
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
           state.tectonicPlates.cells.size() == state.grid->totalCellCount &&
           state.tectonicPlates.edges.size() == state.grid->edges.size() &&
           state.tectonicPlates.plates.size() == state.tectonicPlates.activePlateCount &&
           state.crust.cells.size() == state.grid->totalCellCount &&
           state.crust.edges.size() == state.grid->edges.size() &&
           state.isostasy.cells.size() == state.grid->totalCellCount &&
           crustEvolution::areCrustInputColumnsValid(state.crust) &&
           std::isfinite(state.configuration.maximumSecularStepYears) &&
           state.configuration.maximumSecularStepYears > 0.0 && std::isfinite(targetElapsedSeconds) &&
           targetElapsedSeconds >= state.elapsedSeconds;
}

[[nodiscard]] double selectCanonicalSubstepDurationSeconds(const SecularThermalPlanetState& state) noexcept {
    const double secondsPerYear = chronology::secondsPerJulianYear;
    const double ageYears = state.elapsedSeconds / secondsPerYear;
    double limitSeconds = state.configuration.maximumSecularStepYears * secondsPerYear;

    if (ageYears < 1.0e8) {
        limitSeconds = std::min(limitSeconds, 1.0e6 * secondsPerYear);
    }

    // Physical cooling-rate bound: keep upper-mantle cooling <= 35 K per canonical substep, including cells still
    // inside the turbulent magma-ocean mush transition (phi > 0.30) so explicit start-of-step conductance cannot jump.
    double maximumGeothermalFlux = 0.0;
    for (const auto& cell : state.cells) {
        maximumGeothermalFlux = std::max(maximumGeothermalFlux, cell.geothermalHeatFluxWattsPerSquareMeter);
        if (cell.mantleMeltFraction > magmaOceanCouplingLowerMeltFraction) {
            const double activeMagmaFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(
                cell.mantlePotentialTemperatureKelvin, cell.surfaceTemperatureKelvin, cell.mantleMeltFraction,
                state.configuration.surfaceGravityMetersPerSecondSquared);
            maximumGeothermalFlux = std::max(maximumGeothermalFlux, activeMagmaFlux);
        }
    }
    if (maximumGeothermalFlux > 0.0) {
        const double upperMantleColumnHeatCapacity =
            upperMantleMassFraction * (mantleTotalMassKilograms / state.grid->totalSurfaceAreaSquareMeters) *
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

} // namespace

bool advanceSecularThermalCanonicalSteps(SecularThermalPlanetState& canonicalState, double targetElapsedSeconds,
                                         std::stop_token cancellationToken) {
    if (!validateStateAndTarget(canonicalState, targetElapsedSeconds)) {
        canonicalState.lastAdvanceSucceeded = false;
        return false;
    }
    if (cancellationToken.stop_requested()) {
        summarizeSecularThermalPlanet(canonicalState, false);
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
    SecularThermalSubstepWorkspace scratch(canonicalState.cells.size());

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
        if (nextElapsed > targetElapsedSeconds) {
            break;
        }

        // Deterministic substep halving fallback when advection subcycle budget or solver tolerance rejects a step.
        bool stepSucceeded = false;
        for (int halvingAttempt = 0; halvingAttempt <= 8; ++halvingAttempt) {
            if (cancellationToken.stop_requested()) {
                summarizeSecularThermalPlanet(canonicalState, false);
                canonicalState.lastAdvanceSucceeded = false;
                return false;
            }
            const double effectiveStepSeconds = nextElapsed - canonicalState.elapsedSeconds;
            if (effectiveStepSeconds > 0.0 &&
                executeSecularThermalSubstep(canonicalState, effectiveStepSeconds, nextElapsed, orbitConfiguration,
                                             interiorConfiguration, scratch)) {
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

bool advanceSecularThermalPlanet(SecularThermalPlanetState& state, double targetElapsedSeconds,
                                 std::stop_token cancellationToken) {
    if (!advanceSecularThermalCanonicalSteps(state, targetElapsedSeconds, cancellationToken)) {
        return false;
    }
    const double remainingSeconds = targetElapsedSeconds - state.elapsedSeconds;
    if (remainingSeconds > 0.0) {
        if (cancellationToken.stop_requested()) {
            state.lastAdvanceSucceeded = false;
            return false;
        }
        const auto orbitConfiguration = astronomy::makePostImpactOrbitConfiguration();
        auto interiorConfiguration = state.configuration.interiorConfiguration;
        interiorConfiguration.enableRadiogenicDecay = state.configuration.enableRadiogenicHeating;
        SecularThermalSubstepWorkspace scratch(state.cells.size());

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
            const double nextElapsed = (candidateStep == (targetElapsedSeconds - state.elapsedSeconds))
                                           ? targetElapsedSeconds
                                           : (state.elapsedSeconds + candidateStep);
            const double effectiveStepSeconds = nextElapsed - state.elapsedSeconds;
            if (effectiveStepSeconds > 0.0 &&
                executeSecularThermalSubstep(state, effectiveStepSeconds, nextElapsed, orbitConfiguration,
                                             interiorConfiguration, scratch)) {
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

bool sampleSecularThermalPlanetAtTarget(const SecularThermalPlanetState& canonicalState, double targetElapsedSeconds,
                                        SecularThermalPlanetState& sampledStateOut, std::stop_token cancellationToken) {
    if (!validateStateAndTarget(canonicalState, targetElapsedSeconds)) {
        return false;
    }
    sampledStateOut = canonicalState;
    return advanceSecularThermalPlanet(sampledStateOut, targetElapsedSeconds, cancellationToken);
}

SecularThermalPlanetState evaluateSecularThermalPlanetAtAge(const SecularThermalConfiguration& configuration,
                                                            double targetElapsedSeconds,
                                                            std::shared_ptr<const sphere::VoronoiSphereGrid> grid) {
    SecularThermalPlanetState state = initializeSecularThermalPlanet(configuration, std::move(grid));
    if (!state.lastAdvanceSucceeded) {
        return state;
    }
    state.lastAdvanceSucceeded = advanceSecularThermalPlanet(state, targetElapsedSeconds);
    return state;
}

} // namespace derivean::simulation::secularThermal
