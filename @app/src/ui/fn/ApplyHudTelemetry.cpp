#include "ui/fn/ApplyHudTelemetry.hpp"

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/binding/fn/SetDocumentElementActive.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {

namespace {

void formatSimulationElapsedTime(char* buffer, std::size_t bufferCapacity, double elapsedSeconds) noexcept {
    const double elapsedYears = elapsedSeconds / orbit::secondsPerJulianYear;
    if (elapsedYears >= 1.0e9) {
        std::snprintf(buffer, bufferCapacity, "%.2f Gy", elapsedYears * 1.0e-9);
    } else if (elapsedYears >= 1.0e6) {
        std::snprintf(buffer, bufferCapacity, "%.2f My", elapsedYears * 1.0e-6);
    } else if (elapsedYears >= 1.0e3) {
        std::snprintf(buffer, bufferCapacity, "%.2f ky", elapsedYears * 1.0e-3);
    } else if (elapsedSeconds >= orbit::secondsPerJulianYear) {
        std::snprintf(buffer, bufferCapacity, "%.2f y", elapsedYears);
    } else if (elapsedSeconds >= orbit::secondsPerDay) {
        std::snprintf(buffer, bufferCapacity, "%.2f d", elapsedSeconds / orbit::secondsPerDay);
    } else {
        std::snprintf(buffer, bufferCapacity, "%.1f s", elapsedSeconds);
    }
}

} // namespace

void applyClockTelemetryToDocument(Rml::ElementDocument& document, const HudClockTelemetry& telemetry) {
    char worldTime[48]{};
    formatSimulationElapsedTime(worldTime, sizeof(worldTime),
                                simulation::time::toApproximateTotalSeconds(telemetry.worldElapsedSimulationClock));
    setDocumentElementText(document, "simulation-time", worldTime);
    setDocumentElementActive(document, "live-time", !telemetry.isSimulationPaused);
    setDocumentElementActive(document, "pause-time", telemetry.isSimulationPaused);
}

} // namespace derivean::application::ui
