#include "ui/service/DiagnosticHud.hpp"

#include "cooling-settling-inspector/fn/ComputeCoolingSettlingPreview.hpp"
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
    auto controls = std::make_unique<ElasticSampleControls>(*document_, snapshot->solidCarrierLayerDepthMeters, mode);
    if (!controls->attach()) {
        return false;
    }
    elasticSampleControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
