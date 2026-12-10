#include "ui/service/DiagnosticHud.hpp"

#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <numbers>

namespace derivean::application::ui {

void DiagnosticHud::publishPlanetSize(double referenceRadiusMeters) {
    if (document_ == nullptr) {
        return;
    }
    constexpr double circumferencePerRadius = 2.0 * std::numbers::pi;
    constexpr double metersPerKilometer = 1000.0;
    constexpr double squareMetersPerMillionSquareKilometers = 1.0e12;
    const double surfaceAreaSquareMeters = 4.0 * std::numbers::pi * referenceRadiusMeters * referenceRadiusMeters;

    setDocumentElementNumber(*document_, "planet-reference-radius", "%.0f km",
                             referenceRadiusMeters / metersPerKilometer);
    setDocumentElementNumber(*document_, "planet-circumference", "%.3f km",
                             circumferencePerRadius * referenceRadiusMeters / metersPerKilometer);
    setDocumentElementNumber(*document_, "planet-surface-area", "%.2f M km²",
                             surfaceAreaSquareMeters / squareMetersPerMillionSquareKilometers);
}

} // namespace derivean::application::ui
