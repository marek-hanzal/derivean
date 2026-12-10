#include "ui/service/DiagnosticHud.hpp"

#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-planet-initial-state/schema/PostImpactPlanetOrigin.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>
#include <string>
#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializeImpactSeedControls() {
    if (!document_) {
        return false;
    }
    auto controls = std::make_unique<ImpactSeedControls>();
    if (!controls->attach(*document_)) {
        return false;
    }
    impactSeedControls_ = std::move(controls);
    return true;
}

std::optional<ImpactSeedStep> DiagnosticHud::takeImpactSeedStep() noexcept {
    return impactSeedControls_ ? impactSeedControls_->takeStep() : std::nullopt;
}

void DiagnosticHud::publishPostImpactPlanetOrigin(const simulation::postImpact::PostImpactPlanetOrigin& origin) {
    if (!document_) {
        return;
    }
    const auto seedLabel = origin.impactSeed ? std::to_string(*origin.impactSeed) : "Uniform start";
    setDocumentElementText(*document_, "impact-seed", seedLabel.c_str());
    char temperatureRange[48];
    std::snprintf(temperatureRange, sizeof(temperatureRange), "%.0f–%.0f K",
                  origin.initialMinimumSurfaceTemperatureKelvin, origin.initialMaximumSurfaceTemperatureKelvin);
    setDocumentElementText(*document_, "impact-initial-surface-temperature", temperatureRange);
    setDocumentElementNumber(*document_, "impact-core-mass-share", "%.1f%% by mass",
                             simulation::postImpact::coreMassFraction * 100.0);
}

} // namespace derivean::application::ui
