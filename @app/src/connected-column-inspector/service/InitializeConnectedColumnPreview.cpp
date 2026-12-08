#include "ui/service/DiagnosticHud.hpp"

#include "cooling-settling-inspector/fn/ComputeCoolingSettlingPreview.hpp"
#include "cooling-settling-inspector/fn/ComputeCoolingSettlingSurfaceGravity.hpp"
#include "elastic-sample-inspector/constant/ElasticSampleFixture.hpp"

#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializeConnectedColumnPreview() {
    if (connectedColumnControls_) {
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
    auto controls = std::make_unique<ConnectedColumnControls>(*document_, *gravity);
    if (!controls->attach()) {
        return false;
    }
    connectedColumnControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
