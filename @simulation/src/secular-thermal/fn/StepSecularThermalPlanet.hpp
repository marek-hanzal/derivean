#pragma once

#include "secular-thermal/schema/SecularThermalConfiguration.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include "time/schema/SimulationAdvance.hpp"

#include <memory>
#include <stop_token>

namespace derivean::simulation::secularThermal {

// CaughtUp means the next complete interval lies beyond the target. An observer
// may request a disposable sample of the remainder. Pending retains all work.
[[nodiscard]] time::SimulationProgress wakeSecularThermalPlanet(SecularThermalPlanetState& canonicalState,
                                                                time::SimulationAdvance request,
                                                                std::stop_token cancellationToken = {});

// Advances canonicalState strictly by full canonical physical substeps (determined purely by state
// and configuration, independent of targetElapsedSeconds) while the next canonical substep stays
// <= targetElapsedSeconds. Returns false on invalid input, ULP stall, solver failure, or cancellation
// (leaving canonicalState valid at the last completed canonical substep).
[[nodiscard]] bool advanceSecularThermalCanonicalSteps(SecularThermalPlanetState& canonicalState,
                                                       double targetElapsedSeconds,
                                                       std::stop_token cancellationToken = {});

// Produces an exact path-independent readout at targetElapsedSeconds by advancing a working copy
// of canonicalState across any remaining tail interval without mutating canonicalState.
[[nodiscard]] bool sampleSecularThermalPlanetAtTarget(const SecularThermalPlanetState& canonicalState,
                                                      double targetElapsedSeconds,
                                                      SecularThermalPlanetState& sampledStateOut,
                                                      std::stop_token cancellationToken = {});

// In-place advance from state.elapsedSeconds to targetElapsedSeconds using canonical substeps
// followed by an exact tail substep. Callers reusing state across multiple query ages should
// maintain a canonical state via advanceSecularThermalCanonicalSteps + sampleSecularThermalPlanetAtTarget.
[[nodiscard]] bool advanceSecularThermalPlanet(SecularThermalPlanetState& state, double targetElapsedSeconds,
                                               std::stop_token cancellationToken = {});

// Stateless convenience entry point initializing at Year 0 and advancing to targetElapsedSeconds.
[[nodiscard]] SecularThermalPlanetState evaluateSecularThermalPlanetAtAge(
    const SecularThermalConfiguration& configuration, double targetElapsedSeconds,
    std::shared_ptr<const sphere::VoronoiSphereGrid> grid = nullptr);

} // namespace derivean::simulation::secularThermal
