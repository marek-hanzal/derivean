#include "pressure-driven-shear-inspector/fn/PublishPressureDrivenShear.hpp"

#include "elastic-sample-inspector/constant/ElasticSampleFluidGap.hpp"
#include "elastic-sample-inspector/fn/PublishFluidShearReadings.hpp"
#include "elastic-sample-inspector/fn/SetElasticShearDrawing.hpp"
#include "elastic-shear/fn/EvaluateSimpleShear.hpp"
#include "hydrostatic-head/fn/ComputeHydrostaticHeadPressure.hpp"
#include "plane-poiseuille-flow/fn/EvaluatePlanePoiseuilleFlow.hpp"
#include "plane-poiseuille-flow/fn/SamplePlanePoiseuilleVelocity.hpp"
#include "pressure-driven-shear-inspector/constant/PressureDrivenShearFixture.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::ui {

namespace {

constexpr double liquidDensity = elasticSampleLiquid.carrierDensityKilogramsPerCubicMeter;

bool setVelocityProfile(Rml::ElementDocument& document, double centerlineSpeed, double referenceCenterlineSpeed) {
    constexpr std::array sampleDepthFractions{0.25, 0.5, 0.75};
    constexpr const char* sampleIdentifiers[] = {"sample-pressure-profile-top", "sample-pressure-profile-center",
        "sample-pressure-profile-bottom"};
    for (std::size_t index = 0; index < sampleDepthFractions.size(); ++index) {
        auto* bar = document.GetElementById(sampleIdentifiers[index]);
        if (bar == nullptr) {
            return false;
        }
        const double speed = simulation::planePoiseuilleFlow::samplePlanePoiseuilleVelocityMetersPerSecond(
            centerlineSpeed, sampleDepthFractions[index]);
        // The reference centerline velocity spans 20% of the drawing width to either side of zero.
        const double signedWidth = 20.0 * speed / referenceCenterlineSpeed;
        const double left = 50.0 + std::min(signedWidth, 0.0);
        const double width = std::abs(signedWidth);
        char leftPosition[32];
        char barWidth[32];
        std::snprintf(leftPosition, sizeof(leftPosition), "%.6g%%", left);
        std::snprintf(barWidth, sizeof(barWidth), "%.6g%%", width);
        if (!bar->SetProperty("left", leftPosition) || !bar->SetProperty("width", barWidth)) {
            return false;
        }
    }
    return true;
}

} // namespace

void initializePressureDrivenShearReadings(Rml::ElementDocument& document, double gravityMetersPerSecondSquared) {
    setDocumentElementText(document, "elastic-sample-title", "Pressure-driven shear");
    setDocumentElementText(document, "sample-setting-label", "Reservoir level difference");
    setDocumentElementText(document, "sample-drawing-caption", "Blue bars mark velocity · deformation exaggerated");
    setDocumentElementText(document, "unload-sample", "Equal levels");
    setDocumentElementText(document, "sample-input-power-label", "Pressure input");
    setDocumentElementNumber(document, "sample-fluid-density", "%.0f kg/m³", liquidDensity);
    setDocumentElementNumber(document, "sample-gravity", "%.2f m/s²", gravityMetersPerSecondSquared);
}

bool publishPressureDrivenShear(Rml::ElementDocument& document, Rml::Element& specimen,
    double lengthMeters, double gravityMetersPerSecondSquared, double headMeters) {
    using namespace simulation::planePoiseuilleFlow;
    const auto headPressure = [&](double heightDifference) {
        return simulation::hydrostaticHead::computeHydrostaticHeadPressurePascals(
            liquidDensity, gravityMetersPerSecondSquared, heightDifference);
    };
    const auto pressureDrop = headPressure(headMeters);
    const auto referencePressure = headPressure(pressureShearReferenceHeadMeters);
    if (!pressureDrop || !referencePressure) {
        return false;
    }
    const auto flowAtPressure = [](double pressure) {
        return evaluatePlanePoiseuilleFlow({elasticSampleFluidGapMeters, elasticSampleSideMeters, elasticSampleSideMeters,
            elasticSampleFluidViscosityPascalSeconds, pressure});
    };
    const auto flow = flowAtPressure(*pressureDrop);
    const auto referenceFlow = flowAtPressure(*referencePressure);
    if (!flow || !referenceFlow || referenceFlow->centerlineSpeedMetersPerSecond <= 0.0) {
        return false;
    }
    constexpr double shearModulus = simulation::silicateElasticity::forsteriteShearModulusPascalsAt1200Kelvin;
    const auto elastic = simulation::elasticShear::evaluateSimpleShear(
        {lengthMeters, elasticSampleCrossSectionSquareMeters, shearModulus, flow->forceOnEachWallNewtons});
    if (!elastic) {
        return false;
    }

    publishFluidShearReadings(document, *elastic, flow->forceOnEachWallNewtons, flow->wallShearStressPascals,
        flow->pressurePowerWatts, flow->viscousHeatingWatts);
    setDocumentElementNumber(document, "sample-setting-value", "%.2f m", headMeters);
    setDocumentElementNumber(document, "sample-pressure-drop", "%.3f kPa", *pressureDrop / 1e3);
    setDocumentElementNumber(document, "sample-volume-flow", "%.4f mL/s", flow->volumeFlowCubicMetersPerSecond * 1e6);
    setDocumentElementNumber(document, "sample-pressure-force", "%+.4f N", flow->pressureForceOnFluidNewtons);
    const double dragOnFluidNewtons = -2.0 * flow->forceOnEachWallNewtons;
    setDocumentElementNumber(document, "sample-wall-drag", "%+.4f N", dragOnFluidNewtons == 0.0 ? 0.0 : dragOnFluidNewtons);
    setDocumentElementNumber(document, "sample-force-residual", "%+.2e N", flow->pressureForceOnFluidNewtons + dragOnFluidNewtons);

    const double referenceStrain = referenceFlow->wallShearStressPascals / shearModulus;
    return setVelocityProfile(document, flow->centerlineSpeedMetersPerSecond, referenceFlow->centerlineSpeedMetersPerSecond) &&
        setElasticShearDrawing(document, specimen, elastic->shearStrain / referenceStrain);
}

} // namespace derivean::application::ui
