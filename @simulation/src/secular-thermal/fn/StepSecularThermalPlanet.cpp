#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"

#include "crust-evolution/fn/UpdateCrustMassLedger.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleConvectiveTransport.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/ExecuteSecularThermalSubstep.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/ResolveCrustFormation.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
#include "secular-thermal/schema/SecularThermalSubstepWorkspace.hpp"

#include "time/fn/SimulationClockOperations.hpp"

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

    return std::min(limitSeconds, crustFormationStepSeconds(state));
}

// A single path for canonical steps and the final observer-only remainder.
// Re-evaluate the physical limits after every accepted subdivision.
time::SimulationProgress integratePlanet(SecularThermalPlanetState& state, double targetElapsedSeconds,
                                         std::size_t stepBudget, bool includeRemainder,
                                         std::stop_token cancellationToken) {
    using time::SimulationProgress;
    if (!validateStateAndTarget(state, targetElapsedSeconds)) {
        return SimulationProgress::Rejected;
    }
    if (cancellationToken.stop_requested()) {
        return SimulationProgress::Cancelled;
    }
    if (state.elapsedSeconds == targetElapsedSeconds) {
        return SimulationProgress::CaughtUp;
    }

    const auto orbitConfiguration = astronomy::makePostImpactOrbitConfiguration();
    auto interiorConfiguration = state.configuration.interiorConfiguration;
    interiorConfiguration.enableRadiogenicDecay = state.configuration.enableRadiogenicHeating;
    SecularThermalSubstepWorkspace scratch(state.cells.size());
    const auto finish = [&](SimulationProgress progress) {
        summarizeSecularThermalPlanet(state, false);
        return progress;
    };
    while (state.elapsedSeconds < targetElapsedSeconds) {
        double nextElapsed = state.elapsedSeconds + selectCanonicalSubstepDurationSeconds(state);
        if (nextElapsed > targetElapsedSeconds) {
            if (!includeRemainder) {
                break;
            }
            nextElapsed = targetElapsedSeconds;
        }
        if (stepBudget == 0) {
            return finish(SimulationProgress::Pending);
        }
        // A failed attempt leaves all ledgers and the simulation clock at the last accepted instant.
        for (int attempt = 0;; ++attempt) {
            if (cancellationToken.stop_requested()) {
                return finish(SimulationProgress::Cancelled);
            }
            const double durationSeconds = nextElapsed - state.elapsedSeconds;
            if (durationSeconds <= 0.0 || attempt > 8) {
                return finish(SimulationProgress::Rejected);
            }
            if (executeSecularThermalSubstep(state, durationSeconds, nextElapsed, orbitConfiguration,
                                             interiorConfiguration, scratch)) {
                break;
            }
            nextElapsed = state.elapsedSeconds + 0.5 * durationSeconds;
        }
        --stepBudget;
    }
    return finish(SimulationProgress::CaughtUp);
}

} // namespace

time::SimulationProgress wakeSecularThermalPlanet(SecularThermalPlanetState& canonicalState,
                                                  time::SimulationAdvance request, std::stop_token cancellationToken) {
    using namespace time;
    if (!isFiniteSimulationClock(request.target) || compareSimulationClocks(request.target, {}) < 0) {
        return SimulationProgress::Rejected;
    }
    return integratePlanet(canonicalState, toApproximateTotalSeconds(request.target), request.stepBudget, false,
                           cancellationToken);
}

bool advanceSecularThermalCanonicalSteps(SecularThermalPlanetState& canonicalState, double targetElapsedSeconds,
                                         std::stop_token cancellationToken) {
    canonicalState.lastAdvanceSucceeded =
        wakeSecularThermalPlanet(canonicalState, {{targetElapsedSeconds}}, cancellationToken) ==
        time::SimulationProgress::CaughtUp;
    return canonicalState.lastAdvanceSucceeded;
}

bool advanceSecularThermalPlanet(SecularThermalPlanetState& state, double targetElapsedSeconds,
                                 std::stop_token cancellationToken) {
    auto candidate = state;
    if (integratePlanet(candidate, targetElapsedSeconds, time::SimulationAdvance{}.stepBudget, true,
                        cancellationToken) != time::SimulationProgress::CaughtUp) {
        state.lastAdvanceSucceeded = false;
        return false;
    }
    candidate.lastAdvanceSucceeded = true;
    state = std::move(candidate);
    return true;
}

bool sampleSecularThermalPlanetAtTarget(const SecularThermalPlanetState& canonicalState, double targetElapsedSeconds,
                                        SecularThermalPlanetState& sampledStateOut, std::stop_token cancellationToken) {
    if (!validateStateAndTarget(canonicalState, targetElapsedSeconds)) {
        return false;
    }
    auto candidate = canonicalState;
    if (integratePlanet(candidate, targetElapsedSeconds, time::SimulationAdvance{}.stepBudget, true,
                        cancellationToken) != time::SimulationProgress::CaughtUp) {
        return false;
    }
    candidate.lastAdvanceSucceeded = true;
    sampledStateOut = std::move(candidate);
    return true;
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
