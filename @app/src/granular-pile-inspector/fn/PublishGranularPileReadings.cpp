#include "granular-pile-inspector/fn/PublishGranularPileReadings.hpp"

#include "granular-pile-inspector/constant/GranularPileFixture.hpp"
#include "granular-pile/fn/MeasureGranularPile.hpp"
#include "granular-profile-drawing/fn/SetGranularProfileGeometry.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <numbers>

namespace derivean::application::ui {

bool publishGranularPileReadings(Rml::ElementDocument& document,
    simulation::granularPile::GranularPileState current, simulation::granularPile::GranularPileState initial) {
    using simulation::granularPile::measureGranularPile;
    const auto& material = simulation::granularMaterial::referenceAquariumSand;
    const auto start = measureGranularPile(granularSlopeFixtureGeometry, material, initial);
    const auto now = measureGranularPile(granularSlopeFixtureGeometry, material, current);
    const double spacing = granularSlopeFixtureGeometry.centerSpacingMeters;
    if (!start || !now ||
        !setGranularFillHeight(document, "granular-pile-left-fill", now->leftHeightMeters, granularPileWidthMeters) ||
        !setGranularFillHeight(document, "granular-pile-center-fill", now->centerHeightMeters, granularPileWidthMeters) ||
        !setGranularFillHeight(document, "granular-pile-right-fill", now->rightHeightMeters, granularPileWidthMeters) ||
        !setGranularSurfaceLine(document, "granular-pile-left-line", now->leftHeightMeters, now->centerHeightMeters,
            spacing, granularPileWidthMeters) ||
        !setGranularSurfaceLine(document, "granular-pile-right-line", now->centerHeightMeters, now->rightHeightMeters,
            spacing, granularPileWidthMeters)) {
        return false;
    }

    constexpr double degreesPerRadian = 180.0 / std::numbers::pi;
    setDocumentElementNumber(document, "granular-pile-left-height", "%.2f mm", now->leftHeightMeters * 1000.0);
    setDocumentElementNumber(document, "granular-pile-center-height", "%.2f mm", now->centerHeightMeters * 1000.0);
    setDocumentElementNumber(document, "granular-pile-right-height", "%.2f mm", now->rightHeightMeters * 1000.0);
    setDocumentElementNumber(document, "granular-pile-left-angle", "%.2f°", now->leftOutwardSlopeRadians * degreesPerRadian);
    setDocumentElementNumber(document, "granular-pile-right-angle", "%.2f°", now->rightOutwardSlopeRadians * degreesPerRadian);
    setDocumentElementNumber(document, "granular-pile-left-transfer", "%.1f g",
        (current.leftMassKilograms - initial.leftMassKilograms) * 1000.0);
    setDocumentElementNumber(document, "granular-pile-right-transfer", "%.1f g",
        (current.rightMassKilograms - initial.rightMassKilograms) * 1000.0);
    setDocumentElementNumber(document, "granular-pile-total-mass", "%.3f kg", now->totalMassKilograms);
    setDocumentElementNumber(document, "granular-pile-mass-drift", "%+.2e kg", now->totalMassKilograms - start->totalMassKilograms);
    const double gravitationalEnergyLoss = start->gravitationalEnergyJoules - now->gravitationalEnergyJoules;
    const double frictionWork = current.dissipatedEnergyJoules - initial.dissipatedEnergyJoules;
    setDocumentElementNumber(document, "granular-pile-gravity-work", "%.3f mJ", gravitationalEnergyLoss * 1000.0);
    setDocumentElementNumber(document, "granular-pile-dissipated-energy", "%.3f mJ", frictionWork * 1000.0);
    setDocumentElementNumber(document, "granular-pile-energy-drift", "%+.2e J", frictionWork - gravitationalEnergyLoss);
    return true;
}

} // namespace derivean::application::ui
