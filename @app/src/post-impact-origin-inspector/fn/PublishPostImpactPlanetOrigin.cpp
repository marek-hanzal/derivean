#include "ui/service/DiagnosticHud.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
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

void DiagnosticHud::publishPostImpactPlanetOrigin(std::uint64_t impactSeed,
                                                  double initialMinimumSurfaceTemperatureKelvin,
                                                  double initialMaximumSurfaceTemperatureKelvin) {
    if (!document_) {
        return;
    }
    setDocumentElementText(*document_, "impact-seed", std::to_string(impactSeed).c_str());
    char temperatureRange[48];
    std::snprintf(temperatureRange, sizeof(temperatureRange), "%.0f–%.0f K", initialMinimumSurfaceTemperatureKelvin,
                  initialMaximumSurfaceTemperatureKelvin);
    setDocumentElementText(*document_, "impact-initial-surface-temperature", temperatureRange);
    setDocumentElementNumber(*document_, "impact-core-mass-share", "%.1f%% by mass",
                             simulation::secularThermal::coreMassFraction * 100.0);
}

} // namespace derivean::application::ui
