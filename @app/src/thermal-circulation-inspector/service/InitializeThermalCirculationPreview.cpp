#include "ui/service/DiagnosticHud.hpp"

#include "thermal-buoyancy-inspector/fn/MakeThermalBuoyancyReference.hpp"

#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializeThermalCirculationPreview() {
    if (thermalCirculationControls_) {
        return true;
    }
    if (document_ == nullptr) {
        return false;
    }
    const auto reference = makeThermalBuoyancyReference();
    if (!reference) {
        return false;
    }
    auto controls = std::make_unique<ThermalCirculationControls>(*document_, *reference);
    if (!controls->attach()) {
        return false;
    }
    thermalCirculationControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
