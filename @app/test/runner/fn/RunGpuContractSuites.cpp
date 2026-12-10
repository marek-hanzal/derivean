#include "runner/fn/RunGpuContractSuites.hpp"

#include "AblationExperimentDurationContractTests.hpp"
#include "CrustAgeOverlayContractTests.hpp"
#include "DepthTargetResizeTests.hpp"
#include "DesktopMapResizeTests.hpp"
#include "FlatMapProjectionContractTests.hpp"
#include "GpuContractTests.hpp"
#include "OrbitalGlobePickingTests.hpp"
#include "ProductionPassPlanContractTests.hpp"
#include "SmallAngleCoriolisTests.hpp"
#include "clock/radiation/RadiationClockChecks.hpp"
#include "clock/radiation/RadiativePhaseBoundaryTests.hpp"
#include "sky/OrbitalAtmosphereTransportTests.hpp"
#include "clock/scheduling/DesktopSchedulerRollbackTests.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <iterator>
#include <string_view>

namespace derivean::application::test {
namespace {

struct GpuContractSuite {
    std::string_view selector;
    const char* fullTimingLabel;
    bool (*run)(const GpuContractContext&);
    bool reportInSummary = false;
    std::string_view selectorAlias{};
};

template <auto verify>
bool runDeviceContract(const GpuContractContext& context) {
    return verify(context.graphicsDevice);
}

template <auto verify>
bool runWindowContract(const GpuContractContext& context) {
    return verify(context.window);
}

constexpr GpuContractSuite suites[]{
    {"depth-target-resize", "depthTargetResize296", runDeviceContract<verifyDepthTargetResize>},
    {"radiative", "radiativeSlice1And76", runDeviceContract<verifyRadiativeCoolingAndDeepTimeJump>, true},
    {"radiative-phase-boundary", "radiativePhaseBoundary352", runDeviceContract<verifyRadiativePhaseBoundaryTransit>},
    {"cold-radiative-warming", "coldRadiativeWarming353", runDeviceContract<clock::radiation::verifyColdRadiativeWarmingSemigroup>},
    {"readback", "asyncReadback75", runDeviceContract<verifyAsyncPlanetReadbackSurvival>, true},
    {"hud-frame-timing", "hudFrameTiming297", runDeviceContract<verifyHudFrameTiming>},
    {"hud-upload-retry", "hudUploadRecovery273", runDeviceContract<verifyHudUploadRecovery>},
    {"material-inspector", "materialInspector361", runDeviceContract<verifyMaterialInspectorClearsStaleValues>},
    {"phase", "phaseTransition77", runDeviceContract<verifyPhaseTransitionAndSolidification77>, true},
    {"solar", "solarSlice3And79", runDeviceContract<verifySolarAstronomyAndCoriolis79>, true},
    {"coriolis", "smallAngleCoriolis355", runDeviceContract<verifySmallAngleCoriolis>},
    {"time", "planetaryClock", runDeviceContract<verifyPlanetSchedulerAndSolarClock>, true},
    {"interior", "interiorSlice41And93", runDeviceContract<verifyInteriorThermalEngineAndCrustGrowth93>, true},
    {"temperature-rate", "temperatureRate158", runDeviceContract<verifyLiveTemperatureRate>},
    {"crust-age", "crustAge167", runDeviceContract<verifyCrustAgePrecision>},
    {"star-sampling", "siderealStarSampling286", runDeviceContract<verifySiderealStarSampling>},
    {"orbital-atmosphere", "orbitalAtmosphere295", runDeviceContract<verifyOrbitalAtmosphereTransport>},
    {"orbital-globe-picking", "orbitalGlobePicking148", runDeviceContract<verifyOrbitalGlobePicking>},
    {"flat-map", "flatMap149", runDeviceContract<verifyFlatMapProjection>},
    {"crust-age-overlay", "crustAgeOverlay327", runDeviceContract<verifyCrustAgeOverlay>},
    {"desktop-map-resize", "desktopMapResize313", runWindowContract<verifyDesktopMapResize>},
    {"warp", "geologicalWarp97", runDeviceContract<verifyGeologicalWarpOverlaysAndAblation97>, false, "geological"},
    {"pass-plan", "productionPassPlan136", runDeviceContract<verifyProductionPassPlanContracts136>},

    {"scheduler-rollback", "schedulerRollback107", runDeviceContract<clock::scheduling::verifyDesktopSchedulerRollback>},
    {"planet-authority", "planetAuthority381", runDeviceContract<verifyPlanetAuthorityAndResetRetry>},
    {"fast", {}, runDeviceContract<verifyFastPhysicsAndMathContracts>},
    {"live-phase-optics", {}, runDeviceContract<verifyLivePhaseOptics>},
    {"orbital-jump", {}, runDeviceContract<verifyOrbitalWarpWorkBudget>},
    {"hud-clock", {}, runDeviceContract<verifyHudSnapshotClock>},
    {"planet-surface", "planetSurface", runDeviceContract<verifyPlanetSurface>},
    {"surface-relief", "surfaceRelief", [](const GpuContractContext&) { return verifySurfaceRelief(); }},
    {"regional-relief", "regionalRelief", [](const GpuContractContext&) { return verifyRegionalSurfaceRelief(); }},
    {"surface-contraction", "surfaceContraction", [](const GpuContractContext&) { return verifySurfaceContraction(); }},
    {"surface-drop", "surfaceDrop", [](const GpuContractContext&) { return verifySurfaceDrop(); }},
    {"surface-strip", "surfaceStrip", [](const GpuContractContext&) { return verifySurfaceStrip(); }},
    {"surface-cooling-session", "surfaceCoolingSession", [](const GpuContractContext&) { return verifySurfaceCoolingSession(); }},
    {"planet-event-map", "planetEventMap", runDeviceContract<verifyPlanetEventMap>},
    {"surface-hud-layout", "surfaceHudLayout", runDeviceContract<verifySurfaceHudLayout>},
    {"surface-heating", "surfaceHeating", runDeviceContract<verifySurfaceHeatingControls>},
    {"thermal-globe-sky", "thermalGlobeSky", runDeviceContract<verifyThermalGlobeSky>},
    {"eclipse-optics", "eclipseOptics", runDeviceContract<verifyEclipseOptics>},
    {"thermal-globe-time", {}, runDeviceContract<verifyThermalGlobeTime>},
    {"segregation-inspector", {}, runDeviceContract<verifySegregationInspector>},
    {"mixture-inspector", {}, runDeviceContract<verifyMixtureInspector>},
    {"coupled-settling-inspector", {}, runDeviceContract<verifyCoupledSettlingInspector>},
    {"closed-settling-inspector", {}, runDeviceContract<verifyClosedSettlingInspector>},
    {"settled-cooling-inspector", {}, runDeviceContract<verifySettledCoolingInspector>},
    {"settling-interface-inspector", {}, runDeviceContract<verifySettlingInterfaceInspector>},
    {"cooling-settling-inspector", {}, runDeviceContract<verifyCoolingSettlingInspector>},
    {"cooling-settling-convection", {}, runDeviceContract<verifyCoolingSettlingComparison>},
    {"post-impact-inspector", {}, runDeviceContract<verifyPostImpactInspector>},
    {"post-impact-cooling-inspector", {}, runDeviceContract<verifyPostImpactCoolingInspector>},
    {"connected-column-inspector", {}, runDeviceContract<verifyConnectedColumnInspector>},
    {"viscous-momentum-inspector", {}, runDeviceContract<verifyViscousMomentumInspector>},
    {"elastic-sample-inspector", {}, runDeviceContract<verifyElasticSampleInspector>},
    {"granular-slope-inspector", {}, runDeviceContract<verifyGranularSlopeInspector>},
    {"granular-pile-inspector", {}, runDeviceContract<verifyGranularPileInspector>},
    {"granular-surface-inspector", {}, runDeviceContract<verifyGranularSurfaceInspector>},
    {"thermal-column-pair-inspector", {}, runDeviceContract<verifyThermalColumnPairInspector>},
    {"thermal-buoyancy-inspector", {}, runDeviceContract<verifyThermalBuoyancyInspector>},
    {"thermal-circulation-inspector", {}, runDeviceContract<verifyThermalCirculationInspector>},
    {"inclined-shear-inspector", {}, runDeviceContract<verifyInclinedShearInspector>},
    {"plastic-shear-inspector", {}, runDeviceContract<verifyPlasticShearInspector>},
    {"elastic-shear-inspector", {}, runDeviceContract<verifyElasticShearInspector>},
    {"flow-driven-shear-inspector", {}, runDeviceContract<verifyFlowDrivenShearInspector>},
    {"pressure-driven-shear-inspector", {}, runDeviceContract<verifyPressureDrivenShearInspector>},
    {"planet-inspection", {}, runDeviceContract<verifyBlockingPlanetInspectionPreservesAsyncSnapshot>},
    {"radiogenic", {}, runDeviceContract<verifyIndependentRadiogenicHeating>},
    {"ablation-submission", {}, runDeviceContract<verifyAblationFrameSubmission282>},
};

} // namespace

bool runSelectedGpuContract(const char* selector, const GpuContractContext& context) {
    const auto start = std::chrono::steady_clock::now();
    const std::string_view name(selector);
    const auto suite = std::find_if(std::begin(suites), std::end(suites), [&](const GpuContractSuite& entry) {
        return !name.empty() && (name == entry.selector || name == entry.selectorAlias);
    });
    bool passed = false;
    if (suite == std::end(suites)) {
        std::fprintf(stderr, "[test-gpu] unknown --only suite: %s\n", selector);
    } else {
        passed = suite->run(context);
    }
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::printf("[test-gpu] suite=%s result=%s elapsed=%.2fs\n", selector, passed ? "PASS" : "FAIL", seconds);
    return passed;
}

GpuContractResults runFullGpuContracts(const GpuContractContext& context) {
    GpuContractResults results;
    for (const auto& suite : suites) {
        if (suite.fullTimingLabel == nullptr) {
            continue;
        }
        const auto start = std::chrono::steady_clock::now();
        const bool passed = suite.run(context);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        std::printf("[test-gpu] timing %-22s = %5.2fs (%s)\n", suite.fullTimingLabel, seconds, passed ? "PASS" : "FAIL");
        results.passed &= passed;
        if (suite.reportInSummary) {
            results.summaryResults.emplace_back(suite.fullTimingLabel, passed);
        }
    }
    return results;
}

void printGpuContractSummary(const GpuContractResults& results) {
    for (const auto& [label, passed] : results.summaryResults) {
        std::printf(" | %s=%s", label, passed ? "PASS" : "FAIL");
    }
}

} // namespace derivean::application::test
