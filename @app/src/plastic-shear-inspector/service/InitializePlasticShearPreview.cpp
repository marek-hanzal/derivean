#include "ui/service/DiagnosticHud.hpp"

#include "cooling-settling-inspector/fn/ComputeCoolingSettlingPreview.hpp"
#include "plastic-shear-inspector/constant/MakePlasticShearFixture.hpp"

#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializePlasticShearPreview() {
    if (plasticShearControls_) {
        return true;
    }
    if (document_ == nullptr) {
        return false;
    }
    const auto snapshot = computeCoolingSettlingPreview(elasticSampleAgeSeconds);
    if (!snapshot) {
        return false;
    }
    const auto sample = makePlasticShearFixture(snapshot->solidCarrierLayerDepthMeters);
    auto controls = std::make_unique<PlasticShearControls>(*document_, sample);
    if (!controls->attach()) {
        return false;
    }
    plasticShearControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
