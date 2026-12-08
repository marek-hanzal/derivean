#include "ui/service/DiagnosticHud.hpp"

#include "cooling-settling-inspector/fn/ComputeCoolingSettlingPreview.hpp"
#include "elastic-sample-inspector/constant/ElasticSampleFixture.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"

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
    if (!snapshot || snapshot->shells.empty()) {
        return false;
    }
    const double radiusMeters = snapshot->shells.back().innerDepthMeters;
    const double massKilograms = snapshot->dispersedMassKilograms + snapshot->carrierMassKilograms;
    const double gravityMetersPerSecondSquared = simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
        massKilograms / (radiusMeters * radiusMeters);
    auto controls = std::make_unique<ElasticSampleControls>(
        *document_, snapshot->solidCarrierLayerDepthMeters, gravityMetersPerSecondSquared, mode);
    if (!controls->attach()) {
        return false;
    }
    elasticSampleControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
