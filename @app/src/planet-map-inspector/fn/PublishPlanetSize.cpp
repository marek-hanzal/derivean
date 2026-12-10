#include "ui/service/DiagnosticHud.hpp"

#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "surface-relief/fn/ComputeRadialSurfaceElevation.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <cmath>
#include <numbers>

namespace derivean::application::ui {

void DiagnosticHud::publishPlanetSize(const simulation::postImpact::PostImpactPlanetCooling& cooling) {
    if (document_ == nullptr) {
        return;
    }
    constexpr double referenceRadiusMeters = simulation::postImpact::surfaceRadiusMeters;
    constexpr double referenceAreaSquareMeters = 4.0 * std::numbers::pi * referenceRadiusMeters * referenceRadiusMeters;
    constexpr double circumferencePerRadius = 2.0 * std::numbers::pi;
    constexpr double metersPerKilometer = 1000.0;
    constexpr double millimetersPerMeter = 1000.0;

    // Project the summed lid-volume change onto a sphere with the same volume.
    const double radiusChangeMeters = engine::surfaceExplorer::computeRadialSurfaceElevationMeters(
        cooling.solidLidVolumeChangeCubicMeters / referenceAreaSquareMeters, referenceRadiusMeters);
    const double equivalentRadiusMeters = referenceRadiusMeters + radiusChangeMeters;
    setDocumentElementNumber(*document_, "planet-reference-radius", "%.0f km",
                             referenceRadiusMeters / metersPerKilometer);
    setDocumentElementNumber(*document_, "planet-equivalent-radius", "%.3f km",
                             equivalentRadiusMeters / metersPerKilometer);
    setDocumentElementNumber(*document_, "planet-equivalent-circumference", "%.3f km",
                             circumferencePerRadius * equivalentRadiusMeters / metersPerKilometer);
    const double circumferenceChangeMeters = circumferencePerRadius * radiusChangeMeters;
    const bool showMillimeters = circumferenceChangeMeters != 0.0 && std::abs(circumferenceChangeMeters) < 1.0;
    setDocumentElementNumber(*document_, "planet-circumference-change", showMillimeters ? "%+.3g mm" : "%+.2f m",
                             showMillimeters ? circumferenceChangeMeters * millimetersPerMeter
                                             : circumferenceChangeMeters);
}

} // namespace derivean::application::ui
