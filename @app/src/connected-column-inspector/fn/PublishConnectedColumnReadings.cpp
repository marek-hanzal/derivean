#include "connected-column-inspector/fn/PublishConnectedColumnReadings.hpp"

#include "connected-column-inspector/constant/ConnectedColumnFixture.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <algorithm>
#include <cstdio>

namespace derivean::application::ui {

namespace {

void setLiquidHeight(Rml::ElementDocument& document, const char* identifier, double heightMeters) {
    if (auto* element = document.GetElementById(identifier)) {
        const double visibleFraction = std::clamp(heightMeters / connectedColumnDrawingHeightMeters, 0.0, 1.0);
        char height[32];
        std::snprintf(height, sizeof(height), "%.5f%%", visibleFraction * 100.0);
        element->SetProperty("height", height);
    }
}

} // namespace

void publishConnectedColumnReadings(Rml::ElementDocument& document,
    const simulation::connectedLiquidColumns::ConnectedLiquidColumnReadings& current,
    const simulation::connectedLiquidColumns::ConnectedLiquidColumnReadings& initial,
    const simulation::connectedLiquidColumns::ConnectedLiquidColumnState& state, double elapsedSeconds) {
    setLiquidHeight(document, "left-communicating-column-liquid", current.leftSurfaceHeightMeters);
    setLiquidHeight(document, "right-communicating-column-liquid", current.rightSurfaceHeightMeters);
    setDocumentElementNumber(document, "column-elapsed-seconds", "%.1f min", elapsedSeconds / 60.0);
    setDocumentElementNumber(document, "left-column-height", "%.2f mm", current.leftSurfaceHeightMeters * 1000.0);
    setDocumentElementNumber(document, "right-column-height", "%.2f mm", current.rightSurfaceHeightMeters * 1000.0);
    setDocumentElementNumber(document, "column-hydrostatic-head", "%+.1f Pa", current.hydrostaticHeadPressurePascals);
    setDocumentElementNumber(document, "column-volume-flow", "%+.3f µL/s", state.leftToRightFlowCubicMetersPerSecond * 1e9);
    setDocumentElementNumber(document, "column-viscous-power", "%.3f µW", current.viscousPowerWatts * 1e6);
    setDocumentElementNumber(document, "column-total-mass", "%.3f g", current.totalMassKilograms * 1000.0);
    setDocumentElementNumber(document, "column-mass-drift", "%+.2e kg", current.totalMassKilograms - initial.totalMassKilograms);
    setDocumentElementNumber(document, "column-gravitational-energy", "%.3f µJ", current.gravitationalEnergyJoules * 1e6);
    setDocumentElementNumber(document, "column-kinetic-energy", "%.3f µJ", current.kineticEnergyJoules * 1e6);
    setDocumentElementNumber(document, "column-heat-generated", "%.3f µJ", state.accumulatedHeatJoules * 1e6);
    const double energyDrift = (current.gravitationalEnergyJoules - initial.gravitationalEnergyJoules) +
        (current.kineticEnergyJoules - initial.kineticEnergyJoules) + state.accumulatedHeatJoules;
    setDocumentElementNumber(document, "column-energy-drift", "%+.2e J", energyDrift);
}

} // namespace derivean::application::ui
