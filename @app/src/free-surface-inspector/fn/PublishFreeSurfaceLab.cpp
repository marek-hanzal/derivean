#include "ui/service/DiagnosticHud.hpp"

#include "free-surface-inspector/schema/FreeSurfaceLabReading.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::ui {
namespace {

void publishDepthProfile(Rml::ElementDocument& document, std::span<const double> offsets, double halfScaleMeters) {
    auto* profile = document.GetElementById("free-surface-profile");
    if (!profile) return;
    Rml::String markup;
    for (double offset : offsets) {
        const double verticalPercent = halfScaleMeters > 0.0 ? 50.0 - 50.0 * offset / halfScaleMeters : 50.0;
        char column[140];
        std::snprintf(column, sizeof(column),
            "<div class=\"profile-cell\"><div class=\"profile-level\" style=\"top:%.4f%%\"/></div>",
            std::clamp(verticalPercent, 1.0, 99.0));
        markup += column;
    }
    profile->SetInnerRML(markup);
}

} // namespace

void DiagnosticHud::publishFreeSurfaceLab(const FreeSurfaceLabReading& reading) {
    if (!document_) return;
    const auto offsets = reading.surfaceOffsetsMeters;
    const auto extremes = std::ranges::minmax(offsets);
    const double reliefMeters = extremes.max - extremes.min;
    const double halfScaleMeters = std::max(std::abs(extremes.min), std::abs(extremes.max));
    const bool solid = reading.solidCells == offsets.size();
    const double elapsed = reading.elapsedSeconds;
    if (elapsed < 60.0) {
        setDocumentElementNumber(*document_, "free-surface-clock", "%.1f s", elapsed);
    } else if (elapsed < 3600.0) {
        setDocumentElementNumber(*document_, "free-surface-clock", "%.1f min", elapsed / 60.0);
    } else {
        setDocumentElementNumber(*document_, "free-surface-clock", "%.2f h", elapsed / 3600.0);
    }
    setDocumentElementText(*document_, "free-surface-start", reading.flatStart ? "Flat level" : "Raised band");
    setDocumentElementText(*document_, "free-surface-status", solid ? "Solid" : reading.jumping ? "Advancing…" : "Cooling");
    char solidCells[40];
    std::snprintf(solidCells, sizeof(solidCells), "%zu / %zu", reading.solidCells, offsets.size());
    setDocumentElementText(*document_, "free-surface-solid-cells", solidCells);
    setDocumentElementNumber(*document_, "free-surface-center", "%.3f m", reading.centerDepthMeters);
    setDocumentElementNumber(*document_, "free-surface-temperature", "%.1f K", reading.centerTemperatureKelvin);
    setDocumentElementNumber(*document_, "free-surface-radiated", "%.3e J", reading.radiatedJoules);
    setDocumentElementNumber(*document_, "free-surface-energy-drift", "%+.2e", reading.relativeEnergyDrift);
    setDocumentElementNumber(*document_, "free-surface-relief-initial", "%.2f mm", reading.initialReliefMeters * 1000.0);
    setDocumentElementNumber(*document_, "free-surface-relief-current", "%.2f mm", reliefMeters * 1000.0);
    setDocumentElementNumber(*document_, "free-surface-profile-scale", "±%.2f mm", halfScaleMeters * 1000.0);
    publishDepthProfile(*document_, offsets, halfScaleMeters);
}

} // namespace derivean::application::ui
