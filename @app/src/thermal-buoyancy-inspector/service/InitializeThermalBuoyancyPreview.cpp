#include "ui/service/DiagnosticHud.hpp"

#include "thermal-buoyancy-inspector/fn/MakeThermalBuoyancyReference.hpp"

#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializeThermalBuoyancyPreview() {
    if (thermalBuoyancyControls_) {
        return true;
    }
    if (document_ == nullptr) {
        return false;
    }
    const auto reference = makeThermalBuoyancyReference();
    if (!reference) {
        return false;
    }
    auto controls = std::make_unique<ThermalBuoyancyControls>(*document_, *reference);
    if (!controls->attach()) {
        return false;
    }
    thermalBuoyancyControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
