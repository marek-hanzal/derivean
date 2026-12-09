#include "viscous-momentum-inspector/fn/PublishViscousMomentumReadings.hpp"

#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "viscous-momentum-inspector/constant/ViscousMomentumFixture.hpp"

#include <algorithm>
#include <cstdio>

namespace derivean::application::ui {

namespace {

void setSpeedBar(Rml::ElementDocument& document, const char* identifier, double speedMetersPerSecond) {
    if (auto* bar = document.GetElementById(identifier)) {
        const double fraction = std::clamp(speedMetersPerSecond / flowShearMaximumSpeedMetersPerSecond, 0.0, 1.0);
        char width[32];
        std::snprintf(width, sizeof(width), "%.5f%%", 100.0 * fraction);
        bar->SetProperty("width", width);
    }
}

} // namespace

void publishViscousMomentumReadings(Rml::ElementDocument& document,
    simulation::viscousMomentumExchange::ViscousMomentumState state, double elapsedSeconds) {
    const double firstMomentum = state.firstMomentumKilogramMetersPerSecond;
    const double secondMomentum = state.secondMomentumKilogramMetersPerSecond;
    const double firstVelocity = firstMomentum / momentumFixtureFace.firstMassKilograms;
    const double secondVelocity = secondMomentum / momentumFixtureFace.secondMassKilograms;
    const double kineticEnergy = 0.5 * (firstMomentum * firstVelocity + secondMomentum * secondVelocity);
    constexpr double initialMomentum = momentumFixtureInitialState.firstMomentumKilogramMetersPerSecond;
    constexpr double initialKineticEnergy = 0.5 * initialMomentum * flowShearMaximumSpeedMetersPerSecond;
    const double totalMomentum = firstMomentum + secondMomentum;

    setSpeedBar(document, "first-fluid-speed-bar", firstVelocity);
    setSpeedBar(document, "second-fluid-speed-bar", secondVelocity);
    setDocumentElementNumber(document, "momentum-elapsed-time", "%.1f µs", elapsedSeconds * 1e6);
    setDocumentElementNumber(document, "first-fluid-velocity", "%.2f cm/s", firstVelocity * 100.0);
    setDocumentElementNumber(document, "second-fluid-velocity", "%.2f cm/s", secondVelocity * 100.0);
    setDocumentElementNumber(document, "first-fluid-momentum-change", "%+.3f µN·s", (firstMomentum - initialMomentum) * 1e6);
    setDocumentElementNumber(document, "second-fluid-momentum-change", "%+.3f µN·s", secondMomentum * 1e6);
    setDocumentElementNumber(document, "total-fluid-momentum", "%.3f µN·s", totalMomentum * 1e6);
    setDocumentElementNumber(document, "momentum-residual", "%+.2e N·s", totalMomentum - initialMomentum);
    setDocumentElementNumber(document, "fluid-kinetic-energy", "%.3f µJ", kineticEnergy * 1e6);
    setDocumentElementNumber(document, "fluid-heat-generated", "%.3f µJ", state.accumulatedHeatJoules * 1e6);
    setDocumentElementNumber(document, "fluid-energy-residual", "%+.2e J", (kineticEnergy - initialKineticEnergy) + state.accumulatedHeatJoules);
}

} // namespace derivean::application::ui
