#include "ui/service/DiagnosticHud.hpp"

#include "cooling-settling-inspector/fn/ComputeCoolingSettlingPreview.hpp"
#include "elastic-sample-inspector/constant/ElasticSampleFixture.hpp"
#include "olivine-shear-reference/constant/OlivineShearReference.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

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
    const simulation::elastoplasticShear::ElastoplasticShearSample sample{
        snapshot->solidCarrierLayerDepthMeters,
        elasticSampleCrossSectionSquareMeters,
        simulation::silicateElasticity::forsteriteShearModulusPascalsAt1200Kelvin,
        simulation::olivineShearReference::olivineShearYieldProxyPascals,
    };
    auto controls = std::make_unique<PlasticShearControls>(*document_, sample);
    if (!controls->attach()) {
        return false;
    }
    plasticShearControls_ = std::move(controls);
    return true;
}

} // namespace derivean::application::ui
