#include "ui/service/DiagnosticHud.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-surface-inspector/schema/PlanetSurfaceInspectorReading.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <format>

namespace derivean::application::ui {

bool DiagnosticHud::initializePlanetSurfaceInspector() {
    if (!document_) {
        return false;
    }
    auto controls = std::make_unique<PlanetSurfaceInspectorControls>();
    if (!controls->attach(*document_)) {
        return false;
    }
    controls->updateLayout(static_cast<float>(viewportWidthPixels_) / displayDensityScale_);
    planetSurfaceInspector_ = std::move(controls);
    return true;
}

void DiagnosticHud::togglePlanetSurfaceInspector() {
    if (planetSurfaceInspector_) {
        planetSurfaceInspector_->toggle();
    }
}

std::optional<std::size_t> DiagnosticHud::planetInspectorPage() const noexcept {
    if (!planetSurfaceInspector_) {
        return std::nullopt;
    }
    return planetSurfaceInspector_->selectedPage();
}

void DiagnosticHud::selectPlanetInspectorPage(std::size_t selection) {
    if (planetSurfaceInspector_ && planetSurfaceInspector_->selectedPage() != selection) {
        planetSurfaceInspector_->selectPage(selection);
    }
}

bool DiagnosticHud::planetSurfaceInspectorVisible() const noexcept {
    return planetSurfaceInspector_ && planetSurfaceInspector_->visible();
}

std::optional<bool> DiagnosticHud::takePlanetSurfaceInspectorVisibilityChange() noexcept {
    return planetSurfaceInspector_ ? planetSurfaceInspector_->takeVisibilityChange() : std::nullopt;
}

void DiagnosticHud::publishPlanetSurfaceReadings(const PlanetSurfaceInspectorReading& reading) {
    if (!document_) {
        return;
    }
    auto& document = *document_;
    const auto direction = reading.playerDirection;
    const auto position =
        simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});
    setDocumentElementText(
        document, "surface-location",
        std::format("{:+.6f}° / {:+.6f}°", position.latitudeDegrees, position.longitudeDegrees).c_str());
    setDocumentElementText(document, "surface-cell-index", std::to_string(reading.cellIndex).c_str());
    setDocumentElementNumber(document, "surface-ground-elevation", "%+.4f m", reading.groundElevationMeters);
    setDocumentElementNumber(document, "surface-altitude", "%.2f m", reading.altitudeMeters);

    const bool airborne = !reading.flying && reading.altitudeMeters > 0.0;
    setDocumentElementText(
        document, "surface-motion",
        reading.flying ? "Flight"
                       : (airborne ? (reading.verticalMetersPerSecond < 0.0 ? "Falling" : "Airborne") : "Ground"));
    const auto showRow = [&](const char* identifier, bool visible) {
        if (auto* row = document.GetElementById(identifier)) {
            row->SetProperty("display", visible ? "flex" : "none");
        }
    };
    showRow("surface-cruise-speed-row", reading.flying);
    showRow("surface-vertical-speed-row", airborne);
    showRow("surface-visible-chunks-row", reading.visibleSurfaceChunks.has_value());
    if (reading.flying) {
        setDocumentElementNumber(document, "surface-cruise-speed", "%.1f m/s", reading.cruiseMetersPerSecond);
    }
    if (airborne) {
        setDocumentElementNumber(document, "surface-vertical-speed", "%+.2f m/s", reading.verticalMetersPerSecond);
    }
    if (reading.visibleSurfaceChunks) {
        setDocumentElementText(document, "surface-visible-chunks",
                               std::to_string(*reading.visibleSurfaceChunks).c_str());
    }
}

} // namespace derivean::application::ui
