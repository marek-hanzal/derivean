#include "granular-slope-inspector/fn/PublishGranularSlopeReadings.hpp"

#include "granular-profile-drawing/fn/SetGranularProfileGeometry.hpp"
#include "granular-slope-inspector/constant/GranularSlopeFixture.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <numbers>

namespace derivean::application::ui {

bool publishGranularSlopeReadings(Rml::ElementDocument& document,
    const simulation::granularSlope::GranularSlopeReadings& current,
    const simulation::granularSlope::GranularSlopeReadings& initial,
    const simulation::granularSlope::GranularSlopeState& state, double leftToRightMassKilograms) {
    if (!setGranularFillHeight(document, "granular-slope-left-fill", current.leftHeightMeters, granularSlopeFixtureWidthMeters) ||
        !setGranularFillHeight(document, "granular-slope-right-fill", current.rightHeightMeters, granularSlopeFixtureWidthMeters) ||
        !setGranularSurfaceLine(document, "granular-slope-line", current.leftHeightMeters, current.rightHeightMeters,
            granularSlopeFixtureGeometry.centerSpacingMeters, granularSlopeFixtureWidthMeters)) {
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
