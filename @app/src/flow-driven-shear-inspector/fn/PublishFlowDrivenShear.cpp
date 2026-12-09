#include "flow-driven-shear-inspector/fn/PublishFlowDrivenShear.hpp"

#include "elastic-sample-inspector/fn/PublishFluidShearReadings.hpp"
#include "elastic-sample-inspector/fn/SetElasticShearDrawing.hpp"
#include "elastic-shear/fn/EvaluateSimpleShear.hpp"
#include "flow-driven-shear-inspector/constant/FlowDrivenShearFixture.hpp"
#include "plane-couette-flow/fn/EvaluatePlaneCouetteFlow.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::ui {

void initializeFlowDrivenShearReadings(Rml::ElementDocument& document) {
    setDocumentElementText(document, "elastic-sample-title", "Flow-driven shear");
    setDocumentElementText(document, "sample-setting-label", "Driving wall speed");
    setDocumentElementText(document, "sample-drawing-caption", "Blue line marks velocity · deformation exaggerated");
    setDocumentElementText(document, "unload-sample", "Stop");
}

bool publishFlowDrivenShear(Rml::ElementDocument& document, Rml::Element& specimen,
    double lengthMeters, double wallSpeedMetersPerSecond) {
    const auto flow = simulation::planeCouetteFlow::evaluatePlaneCouetteFlow(
        {elasticSampleFluidGapMeters, elasticSampleCrossSectionSquareMeters, elasticSampleFluidViscosityPascalSeconds,
            wallSpeedMetersPerSecond});
    auto* profile = document.GetElementById("sample-fluid-profile");
    if (!flow || profile == nullptr) {
        return false;
    }
    constexpr double shearModulus = simulation::silicateElasticity::forsteriteShearModulusPascalsAt1200Kelvin;
    const auto elastic = simulation::elasticShear::evaluateSimpleShear(
        {lengthMeters, elasticSampleCrossSectionSquareMeters, shearModulus, flow->forceOnStationaryWallNewtons});
    if (!elastic) {
        return false;
    }

    setDocumentElementNumber(document, "sample-setting-value", "%.0f cm/s", wallSpeedMetersPerSecond * 1e2);
    publishFluidShearReadings(document, *elastic, flow->forceOnStationaryWallNewtons, flow->shearStressPascals,
        flow->drivingWallPowerWatts, flow->viscousHeatingWatts);

    constexpr double referenceShearStrain = elasticSampleFluidViscosityPascalSeconds *
        (flowShearReferenceSpeedMetersPerSecond / elasticSampleFluidGapMeters) / shearModulus;
    constexpr double maximumVelocityGradient = flowShearMaximumSpeedMetersPerSecond / elasticSampleFluidGapMeters;
    // Draw the linear velocity profile from zero at the specimen to the speed at the driving wall.
    const double profileAngleDegrees = std::atan(flow->velocityGradientPerSecond / maximumVelocityGradient) *
        180.0 / std::numbers::pi;
    char profileTransform[32];
    std::snprintf(profileTransform, sizeof(profileTransform), "skewX(%.7fdeg)", -profileAngleDegrees);
    return profile->SetProperty("transform", profileTransform) &&
        setElasticShearDrawing(document, specimen, elastic->shearStrain / referenceShearStrain);
}

} // namespace derivean::application::ui
