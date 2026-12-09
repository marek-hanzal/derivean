#include "ui/service/DiagnosticHud.hpp"

#include "cooling-settling-inspector/fn/ComputeCoolingSettlingPreview.hpp"
#include "cooling-settling-inspector/fn/ComputeCoolingSettlingSurfaceGravity.hpp"
#include "elastic-sample-inspector/constant/ElasticSampleFixture.hpp"

#include <utility>

namespace derivean::application::ui {

bool DiagnosticHud::initializeElasticSamplePreview(ElasticSampleMode mode) {
    if (elasticSampleControls_) {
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
    auto controls = std::make_unique<ElasticSampleControls>(*document_, snapshot->solidCarrierLayerDepthMeters, *gravity, mode);
    if (!controls->attach()) {
        return false;
    }
    elasticSampleControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
