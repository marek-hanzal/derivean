#include "flow-driven-shear-inspector/fn/PublishFlowDrivenShear.hpp"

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
    setDocumentElementNumber(document, "sample-fluid-gap", "%.2f mm", flowShearGapMeters * 1e3);
    setDocumentElementNumber(document, "sample-fluid-viscosity", "%.2f Pa·s", flowShearViscosityPascalSeconds);
}

bool publishFlowDrivenShear(Rml::ElementDocument& document, Rml::Element& specimen,
    double lengthMeters, double wallSpeedMetersPerSecond) {
    const auto flow = simulation::planeCouetteFlow::evaluatePlaneCouetteFlow(
        {flowShearGapMeters, elasticSampleCrossSectionSquareMeters, flowShearViscosityPascalSeconds, wallSpeedMetersPerSecond});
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
    setDocumentElementNumber(document, "sample-tangential-force", "%.3f N", flow->forceOnStationaryWallNewtons);
    setDocumentElementNumber(document, "sample-stress", "%.0f Pa", flow->shearStressPascals);
    setDocumentElementNumber(document, "sample-strain", "%.2f nε", elastic->shearStrain * 1e9);
    setDocumentElementNumber(document, "sample-displacement", "%.4f nm", elastic->lateralDisplacementMeters * 1e9);
    setDocumentElementNumber(document, "sample-elastic-energy", "%.3f pJ", elastic->elasticEnergyJoules * 1e12);
    setDocumentElementNumber(document, "sample-wall-input-power", "%.3f mW", flow->drivingWallPowerWatts * 1e3);
    setDocumentElementNumber(document, "sample-viscous-heating", "%.3f mW", flow->viscousHeatingWatts * 1e3);
    setDocumentElementNumber(document, "sample-power-residual", "%+.2e W", flow->drivingWallPowerWatts - flow->viscousHeatingWatts);

    constexpr double referenceShearStrain = flowShearViscosityPascalSeconds *
        (flowShearReferenceSpeedMetersPerSecond / flowShearGapMeters) / shearModulus;
    constexpr double maximumVelocityGradient = flowShearMaximumSpeedMetersPerSecond / flowShearGapMeters;
    // Draw the linear velocity profile from zero at the specimen to the speed at the driving wall.
    const double profileAngleDegrees = std::atan(flow->velocityGradientPerSecond / maximumVelocityGradient) *
        180.0 / std::numbers::pi;
    char profileTransform[32];
    std::snprintf(profileTransform, sizeof(profileTransform), "skewX(%.7fdeg)", -profileAngleDegrees);
    return profile->SetProperty("transform", profileTransform) &&
        setElasticShearDrawing(document, specimen, elastic->shearStrain / referenceShearStrain);
}

} // namespace derivean::application::ui
