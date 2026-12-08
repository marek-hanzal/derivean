#include "ui/service/DiagnosticHud.hpp"

#include "cooling-settling-inspector/fn/ComputeCoolingSettlingPreview.hpp"
#include "cooling-settling-inspector/fn/ComputeCoolingSettlingSurfaceGravity.hpp"
#include "plastic-shear-inspector/constant/MakePlasticShearFixture.hpp"

#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializeInclinedShearPreview() {
    if (inclinedShearControls_) {
        return true;
    }
    if (document_ == nullptr) {
        return false;
    }
    const auto snapshot = computeCoolingSettlingPreview(elasticSampleAgeSeconds);
    if (!snapshot) {
        return false;
    }
    const auto gravity = computeCoolingSettlingSurfaceGravityMetersPerSecondSquared(*snapshot);
    if (!gravity) {
        return false;
    }
    auto controls = std::make_unique<InclinedShearControls>(*document_,
        makePlasticShearFixture(snapshot->solidCarrierLayerDepthMeters), *gravity);
    if (!controls->attach()) {
        return false;
    }
    inclinedShearControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
