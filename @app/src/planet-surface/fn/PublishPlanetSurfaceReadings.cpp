#include "ui/service/DiagnosticHud.hpp"

#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

namespace derivean::application::ui {

void DiagnosticHud::publishPlanetSurfaceReadings(double temperatureKelvin, double altitudeMeters, double groundElevationMeters, bool flying,
    bool running, bool computing, bool failed, std::size_t visibleChunks, bool navigationOpen,
    bool lookCaptured, double cruiseMetersPerSecond) {
    if (document_ == nullptr) return;
    if (auto* inspector = document_->GetElementById("surface-inspector")) {
        inspector->SetProperty("display", navigationOpen ? "none" : "flex");
    }
    if (auto* crosshair = document_->GetElementById("surface-crosshair")) {
        crosshair->SetProperty("display", lookCaptured && !navigationOpen ? "block" : "none");
    }
    if (auto* speed = document_->GetElementById("surface-cruise-speed-row")) {
        speed->SetProperty("display", flying ? "flex" : "none");
    }
    if (flying) setDocumentElementNumber(*document_, "surface-cruise-speed", "%.1f m/s", cruiseMetersPerSecond);
    setDocumentElementNumber(*document_, "surface-temperature", "%.3f K", temperatureKelvin);
    setDocumentElementNumber(*document_, "surface-ground-elevation", "%+.3f m", groundElevationMeters);
    setDocumentElementNumber(*document_, "surface-altitude", "%.1f m", altitudeMeters);
    setDocumentElementText(*document_, "surface-motion", flying ? "Flight" : "Ground");
    setDocumentElementText(*document_, "surface-clock-state", failed ? "Step failed" :
        (computing ? "Computing" : (running ? "Running" : "Paused")));
    setDocumentElementNumber(*document_, "surface-visible-chunks", "%.0f", static_cast<double>(visibleChunks));
}

} // namespace derivean::application::ui
