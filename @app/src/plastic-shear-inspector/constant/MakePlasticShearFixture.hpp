#pragma once

#include "elastic-sample-inspector/constant/ElasticSampleFixture.hpp"
#include "elastoplastic-shear/schema/ElastoplasticShearSample.hpp"
#include "olivine-shear-reference/constant/OlivineShearReference.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

namespace derivean::application::ui {

[[nodiscard]] constexpr simulation::elastoplasticShear::ElastoplasticShearSample makePlasticShearFixture(
    double thicknessMeters) noexcept {
    return {
        thicknessMeters, elasticSampleCrossSectionSquareMeters,
        simulation::silicateElasticity::forsteriteShearModulusPascalsAt1200Kelvin,
        simulation::olivineShearReference::olivineShearYieldProxyPascals,
    };
}

} // namespace derivean::application::ui
