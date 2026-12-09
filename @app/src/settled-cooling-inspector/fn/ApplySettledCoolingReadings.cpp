#include "settled-cooling-inspector/fn/ApplySettledCoolingReadings.hpp"

#include "mixture-radial-cooling/constant/ReferenceSettledCooling.hpp"
#include "mixture-radial-cooling/schema/MixtureRadialCoolingState.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {

void applySettledCoolingReadings(Rml::ElementDocument& document,
    const simulation::mixtureRadialCooling::MixtureRadialCoolingState& cooling) {
    char formatted[96];
    const auto setReading = [&](const char* identifier, const char* format, double value) {
        std::snprintf(formatted, sizeof(formatted), format, value);
        setDocumentElementText(document, identifier, formatted);
    };
    setReading("settled-cooling-source-age", "Start after %.0f d of settling",
        simulation::mixtureRadialCooling::referenceSettlingSnapshotAgeSeconds / 86400.0);
    setReading("settled-cooling-surface", "%.2f K", cooling.surfaceTemperatureKelvin);
    setReading("settled-cooling-one-meter", "%.2f K", cooling.oneMeterTemperatureKelvin);
    setReading("settled-cooling-ten-meters", "%.2f K", cooling.tenMetersTemperatureKelvin);
    setReading("settled-cooling-center", "%.2f K", cooling.centerTemperatureKelvin);
    setReading("settled-cooling-stored-loss", "%.5e J", cooling.storedEnergyLossJoules);
    setReading("settled-cooling-radiated", "%.5e J", cooling.radiatedEnergyJoules);
    setReading("settled-cooling-power", "%.4e W", cooling.radiatedPowerWatts);
    if (cooling.radiatedEnergyJoules > 0.0) {
        setReading("settled-cooling-balance", "%+.2e", (cooling.radiatedEnergyJoules - cooling.storedEnergyLossJoules) /
            cooling.radiatedEnergyJoules);
    } else {
        setDocumentElementText(document, "settled-cooling-balance", "—");
    }
}

} // namespace derivean::application::ui
