#include "granular-slope-inspector/fn/PublishGranularSlopeReadings.hpp"

#include "granular-slope-inspector/constant/GranularSlopeFixture.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::ui {

namespace {

bool setFillHeight(Rml::ElementDocument& document, const char* identifier, double heightMeters) {
    auto* fill = document.GetElementById(identifier);
    if (fill == nullptr) {
        return false;
    }
    char height[32];
    std::snprintf(height, sizeof(height), "%.5f%%", 100.0 * heightMeters / granularSlopeFixtureWidthMeters);
    return fill->SetProperty("height", height);
}

bool setSlopeLine(Rml::ElementDocument& document, const simulation::granularSlope::GranularSlopeReadings& profile) {
    auto* line = document.GetElementById("granular-slope-line");
    if (line == nullptr) {
        return false;
    }
    // Both plot axes share the same scale, so the line passes through the centers of the cell surfaces.
    const double heightDifference = profile.leftHeightMeters - profile.rightHeightMeters;
    const double lineLength = std::hypot(granularSlopeFixtureGeometry.centerSpacingMeters, heightDifference);
    char width[32];
    char height[32];
    char rotation[32];
    std::snprintf(width, sizeof(width), "%.5f%%", 100.0 * lineLength / granularSlopeFixtureWidthMeters);
    std::snprintf(height, sizeof(height), "%.5f%%", 100.0 * profile.leftHeightMeters / granularSlopeFixtureWidthMeters);
    std::snprintf(rotation, sizeof(rotation), "rotate(%.5fdeg)", profile.slopeRadians * (180.0 / std::numbers::pi));
    return line->SetProperty("width", width) && line->SetProperty("bottom", height) && line->SetProperty("transform", rotation);
}

} // namespace

bool publishGranularSlopeReadings(Rml::ElementDocument& document,
    const simulation::granularSlope::GranularSlopeReadings& current,
    const simulation::granularSlope::GranularSlopeReadings& initial,
    const simulation::granularSlope::GranularSlopeState& state, double leftToRightMassKilograms) {
    if (!setFillHeight(document, "granular-slope-left-fill", current.leftHeightMeters) ||
        !setFillHeight(document, "granular-slope-right-fill", current.rightHeightMeters) || !setSlopeLine(document, current)) {
        return false;
    }

    setDocumentElementNumber(document, "granular-slope-left-height", "%.2f mm", current.leftHeightMeters * 1000.0);
    setDocumentElementNumber(document, "granular-slope-right-height", "%.2f mm", current.rightHeightMeters * 1000.0);
    setDocumentElementNumber(document, "granular-slope-angle", "%.2f°", current.slopeRadians * (180.0 / std::numbers::pi));
    setDocumentElementNumber(document, "granular-slope-transferred-mass", "%.1f g", leftToRightMassKilograms * 1000.0);
    setDocumentElementNumber(document, "granular-slope-total-mass", "%.3f kg", current.totalMassKilograms);
    setDocumentElementNumber(document, "granular-slope-mass-drift", "%+.2e kg", current.totalMassKilograms - initial.totalMassKilograms);
    setDocumentElementNumber(document, "granular-slope-gravitational-energy", "%.3f mJ", current.gravitationalEnergyJoules * 1000.0);
    setDocumentElementNumber(document, "granular-slope-dissipated-energy", "%.3f mJ", state.dissipatedEnergyJoules * 1000.0);
    const double residual = (current.gravitationalEnergyJoules - initial.gravitationalEnergyJoules) + state.dissipatedEnergyJoules;
    setDocumentElementNumber(document, "granular-slope-energy-drift", "%+.2e J", residual);
    return true;
}

} // namespace derivean::application::ui
