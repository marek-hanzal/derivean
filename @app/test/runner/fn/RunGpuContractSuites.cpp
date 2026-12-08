#include "runner/fn/RunGpuContractSuites.hpp"

#include "AblationExperimentDurationContractTests.hpp"
#include "atmosphere/AtmosphereDynamicsContractTests.hpp"
#include "atmosphere/AtmosphereRadiationContractTests.hpp"
#include "atmosphere/AtmosphereTracerContractTests.hpp"
#include "CrustAgeOverlayContractTests.hpp"
#include "DepthTargetResizeTests.hpp"
#include "DesktopMapResizeTests.hpp"
#include "FlatMapProjectionContractTests.hpp"
#include "GpuContractTests.hpp"
#include "GpuRunnerDeviceFailureContractTests.hpp"
#include "OrbitalGlobePickingTests.hpp"
#include "ProductionPassPlanContractTests.hpp"
#include "SmallAngleCoriolisTests.hpp"
#include "clock/radiation/RadiationClockChecks.hpp"
#include "clock/radiation/RadiativePhaseBoundaryTests.hpp"
#include "clock/scheduling/DesktopSchedulerRollbackTests.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "runner/fn/GpuDeviceFailureDetection.hpp"
#include "runner/service/ScopedGpuErrorObserver.hpp"
#include "sky/OrbitalAtmosphereTransportTests.hpp"

#include <SDL3/SDL_error.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <string>
#include <string_view>

namespace derivean::application::test {
namespace {

template <auto verify>
bool runDeviceContract(const GpuContractContext& context) {
    return verify(context.graphicsDevice);
}

template <auto verify>
bool runWindowContract(const GpuContractContext& context) {
    return verify(context.window);
}

std::string_view resolveSuiteTargetName(const GpuContractSuite& suite) noexcept {
    if (!suite.selector.empty()) {
        return suite.selector;
    }
    if (suite.fullTimingLabel != nullptr) {
        return std::string_view(suite.fullTimingLabel);
    }
    return "<unnamed-suite>";
}

// Full-suite order is preserved for comparison of reports and benchmark receipts.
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
    {"atmosphere-radiation", "atmosphereRadiation383", runDeviceContract<verifyPlanetaryAtmosphereRadiation383>, true},
    {"atmosphere-dynamics", "atmosphereDynamics384", runDeviceContract<verifyPlanetaryAtmosphereDynamics384>, true},
    {"atmosphere-tracer", "atmosphereTracer385", runDeviceContract<verifyPlanetaryAtmosphereTracer385>, true},
    {"fast", {}, runDeviceContract<verifyFastPhysicsAndMathContracts>},
    {"gpu-runner-device-failure", {}, runDeviceContract<verifyGpuRunnerDeviceFailureContract>},
    {"live-phase-optics", {}, runDeviceContract<verifyLivePhaseOptics>},
    {"orbital-jump", {}, runDeviceContract<verifyOrbitalWarpWorkBudget>},
    {"hud-clock", {}, runDeviceContract<verifyHudSnapshotClock>},
    {"planet-inspection", {}, runDeviceContract<verifyBlockingPlanetInspectionPreservesAsyncSnapshot>},
    {"radiogenic", {}, runDeviceContract<verifyIndependentRadiogenicHeating>},
    {"ablation-submission", {}, runDeviceContract<verifyAblationFrameSubmission282>},
};

} // namespace

std::span<const GpuContractSuite> productionGpuContractSuites() noexcept {
    return suites;
}

bool executeSelectedGpuContract(
    std::span<const GpuContractSuite> suiteTable,
    const char* selector,
    const GpuContractContext& context,
    const GpuRunnerOperations& operations
) {
    const auto startTime = std::chrono::steady_clock::now();
    const std::string_view requestedName = selector != nullptr ? std::string_view(selector) : std::string_view{};
    const auto suite = std::find_if(suiteTable.begin(), suiteTable.end(), [&](const GpuContractSuite& entry) {
        return !requestedName.empty() && (requestedName == entry.selector || requestedName == entry.selectorAlias);
    });
    bool passed = false;
    if (suite == suiteTable.end()) {
        if (operations.emitConsoleProgress) {
            std::fprintf(stderr, "[test-gpu] unknown --only suite: %s\n", selector != nullptr ? selector : "<null>");
        }
    } else if (context.graphicsDevice.deviceHandle() == nullptr) {
        const GpuDeviceFailureReport failureReport = evaluateGpuFailureAfterFailedTarget(
            nullptr,
            resolveSuiteTargetName(*suite),
            "device-handle",
            "GPU device handle is null",
            operations
        );
        emitGpuDeviceFailureReport(failureReport, operations);
    } else {
        std::string observedError;
        {
            ScopedGpuErrorObserver errorObserver(operations.forwardObservedGpuLogs);
            SDL_ClearError();
            passed = suite->run(context);
            if (!passed) {
                observedError = resolveObservedGpuError(errorObserver);
            }
        }
        if (!passed) {
            const GpuDeviceFailureReport failureReport = evaluateGpuFailureAfterFailedTarget(
                context.graphicsDevice.deviceHandle(),
                resolveSuiteTargetName(*suite),
                "suite-execution",
                observedError,
                operations
            );
            if (failureReport.confirmed) {
                emitGpuDeviceFailureReport(failureReport, operations);
            }
        }
    }
    const double elapsedSeconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - startTime).count();
    if (operations.emitConsoleProgress) {
        std::printf(
            "[test-gpu] suite=%s result=%s elapsed=%.2fs\n",
            selector != nullptr ? selector : "<null>",
            passed ? "PASS" : "FAIL",
            elapsedSeconds
        );
    }
    return passed;
}

GpuContractResults executeFullGpuContractSuites(
    std::span<const GpuContractSuite> suiteTable,
    const GpuContractContext& context,
    const GpuRunnerOperations& operations
) {
    GpuContractResults results;
    for (const auto& suite : suiteTable) {
        if (suite.fullTimingLabel == nullptr) {
            continue;
        }
        if (context.graphicsDevice.deviceHandle() == nullptr) {
            results.passed = false;
            results.abortedByDeviceFailure = true;
            results.deviceFailure = evaluateGpuFailureAfterFailedTarget(
                nullptr,
                resolveSuiteTargetName(suite),
                "device-handle",
                "GPU device handle is null",
                operations
            );
            emitGpuDeviceFailureReport(results.deviceFailure, operations);
            break;
        }
        const auto startTime = std::chrono::steady_clock::now();
        bool passed = false;
        std::string observedError;
        {
            ScopedGpuErrorObserver errorObserver(operations.forwardObservedGpuLogs);
            SDL_ClearError();
            passed = suite.run(context);
            if (!passed) {
                observedError = resolveObservedGpuError(errorObserver);
            }
        }
        const double elapsedSeconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - startTime).count();
        if (operations.emitConsoleProgress) {
            std::printf(
                "[test-gpu] timing %-22s = %5.2fs (%s)\n",
                suite.fullTimingLabel,
                elapsedSeconds,
                passed ? "PASS" : "FAIL"
            );
        }
        results.passed &= passed;
        if (suite.reportInSummary) {
            results.summaryResults.emplace_back(suite.fullTimingLabel, passed);
        }
        if (passed) {
            continue;
        }

        // Only probe device health after a suite actually fails; healthy suites remain asynchronous.
        const GpuDeviceFailureReport failureReport = evaluateGpuFailureAfterFailedTarget(
            context.graphicsDevice.deviceHandle(),
            resolveSuiteTargetName(suite),
            "suite-execution",
            observedError,
            operations
        );
        if (failureReport.confirmed) {
            results.abortedByDeviceFailure = true;
            results.deviceFailure = failureReport;
            emitGpuDeviceFailureReport(results.deviceFailure, operations);
            break;
        }
    }
    return results;
}

bool runSelectedGpuContract(const char* selector, const GpuContractContext& context) {
    return executeSelectedGpuContract(productionGpuContractSuites(), selector, context);
}

GpuContractResults runFullGpuContracts(const GpuContractContext& context) {
    return executeFullGpuContractSuites(productionGpuContractSuites(), context);
}

void printGpuContractSummary(const GpuContractResults& results) {
    for (const auto& [label, passed] : results.summaryResults) {
        std::printf(" | %s=%s", label, passed ? "PASS" : "FAIL");
    }
}

} // namespace derivean::application::test
