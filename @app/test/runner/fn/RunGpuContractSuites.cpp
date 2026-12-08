#include "runner/fn/RunGpuContractSuites.hpp"

#include "AblationExperimentDurationContractTests.hpp"
#include "CameraSubmergenceTests.hpp"
#include "CrustAgeOverlayContractTests.hpp"
#include "DepthTargetResizeTests.hpp"
#include "DesktopMapResizeTests.hpp"
#include "DesktopSpaceInputTests.hpp"
#include "FlatMapProjectionContractTests.hpp"
#include "GpuContractTests.hpp"
#include "LandingResetTests.hpp"
#include "HorizonSubdivisionTests.hpp"
#include "HorizonLithologyContractTests.hpp"
#include "HorizonSubmissionTests.hpp"
#include "LandingLithologyTests.hpp"
#include "LandingMaterializationRollbackTests.hpp"
#include "OrbitalGlobePickingTests.hpp"
#include "OrbitalPlayerCompassContractTests.hpp"
#include "OrbitalPlayerMarkerReliefTests.hpp"
#include "ProductionPassPlanContractTests.hpp"
#include "ShiftHistoryRollbackTests.hpp"
#include "SmallAngleCoriolisTests.hpp"
#include "SurfaceBedrockEditTests.hpp"
#include "SurfaceEditAnchorTests.hpp"
#include "SurfaceFilmThermalContractTests.hpp"
#include "SurfaceLocalRefluxTests.hpp"
#include "SurfaceInteriorShiftTests.hpp"
#include "SurfaceProbeIntersectionTests.hpp"
#include "SurfaceProbeSamplingTests.hpp"
#include "SurfaceReadbackRetryTests.hpp"
#include "SurfaceShiftDepthTests.hpp"
#include "VoxelShadowCasterTests.hpp"
#include "clock/radiation/RadiationClockChecks.hpp"
#include "clock/radiation/RadiativePhaseBoundaryTests.hpp"
#include "sky/OrbitalAtmosphereTransportTests.hpp"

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
    bool (*runSelected)(const GpuContractContext&) = nullptr;
};

template <auto verify>
bool runDeviceContract(const GpuContractContext& context) {
    return verify(context.graphicsDevice);
}

template <auto verify>
bool runWindowContract(const GpuContractContext& context) {
    return verify(context.window);
}

bool verifyBenchmarkCoupling(const GpuContractContext& context) {
    return verifyDeterministicSurfaceCouplingOverlap(context.graphicsDevice, *context.benchmarkSimulation);
}

bool verifySelectedLandingWarp(const GpuContractContext& context) {
    return verifySurfaceControlWaitsForLanding(context.graphicsDevice) &&
        verifyLandingCancelsOrbitalWarp(context.graphicsDevice);
}

bool verifyFullLandingWarp(const GpuContractContext& context) {
    const bool controlsVerified = verifySurfaceControlWaitsForLanding(context.graphicsDevice);
    const bool replayVerified = verifyLandingReplayAcrossOrbitalWarp(context.graphicsDevice);
    const bool landingVerified = verifyLandingCancelsOrbitalWarp(context.graphicsDevice);
    return controlsVerified && replayVerified && landingVerified;
}

// Full-suite order is significant for comparison of reports and benchmark receipts.
constexpr GpuContractSuite suites[]{
    {{}, "couplingOverlap73", verifyBenchmarkCoupling, true},
    {"landing", "landingPersistence72", runDeviceContract<verifyLandingPersistenceAndWorldAccounting>, true},
    {"same-anchor-landing", "sameAnchorLanding154", runDeviceContract<verifySameAnchorLanding>},
    {"landing-current", "landingPlanetCurrent233", runDeviceContract<verifyLandingPlanetCurrent>},
    {"landing-thin-film", "landingThinFilm234", runDeviceContract<verifyLandingThinFilm>},
    {"landing-lithology", "landingLithology235", runDeviceContract<verifyLandingLithology>},
    {"landing-warp", "landing181And213And214", verifyFullLandingWarp, false, {}, verifySelectedLandingWarp},
    {"landing-reset", "landingReset349", runDeviceContract<verifyResetCancelsLanding>},
    {"landing-materialization", "landingMaterialization236", runDeviceContract<verifyLandingMaterializationAcrossFrameRollback>},
    {"landing-readback", "landingReadback156", runDeviceContract<verifySurfaceReadbackRetry>},
    {"depth-target-resize", "depthTargetResize296", runDeviceContract<verifyDepthTargetResize>},
    {"horizon-submission", "horizonSubmission270", runDeviceContract<verifyHorizonSubmissionRecovery>},
    {"resident-horizon-seam", "residentHorizonSeam275", runDeviceContract<verifyResidentHorizonSeam>},
    {"radiative", "radiativeSlice1And76", runDeviceContract<verifyRadiativeCoolingAndDeepTimeJump>, true},
    {"radiative-phase-boundary", "radiativePhaseBoundary352", runDeviceContract<verifyRadiativePhaseBoundaryTransit>},
    {"cold-radiative-warming", "coldRadiativeWarming353", runDeviceContract<clock::radiation::verifyColdRadiativeWarmingSemigroup>},
    {"shared-replay-fence", "sharedReplayFence161", runDeviceContract<verifySharedReplayFenceRetirement>},
    {"readback", "asyncReadback75", runDeviceContract<verifyAsyncPlanetReadbackSurvival>, true},
    {"hud-frame-timing", "hudFrameTiming297", runDeviceContract<verifyHudFrameTiming>},
    {"hud-upload-retry", "hudUploadRecovery273", runDeviceContract<verifyHudUploadRecovery>},
    {"material-inspector", "materialInspector361", runDeviceContract<verifyMaterialInspectorClearsStaleValues>},
    {"local-game-clock", "localGameClock240", runDeviceContract<verifyLocalGameClock>},
    {"probe-map-retry", "probeMapRetry239", runDeviceContract<verifyProbeReadbackMapRecovery>},
    {"phase", "phaseTransition77", runDeviceContract<verifyPhaseTransitionAndSolidification77>, true},
    {"probe-viscosity", "surfaceProbeViscosity224", runDeviceContract<verifySurfaceProbeViscosity>},
    {"horizon-rates", "horizonInspectionRates348", runDeviceContract<verifyHorizonInspectionRates348>},
    {"enthalpy", "enthalpyHandoff78", runDeviceContract<verifyEnthalpyHandoffAcrossPhaseBoundaries78>, true},
    {"shift-history-rollback", "shiftHistoryRollback180", runDeviceContract<verifyShiftHistoryFrameRollback>},
    {"replay-journal", "replayJournal219", runDeviceContract<verifyReplayJournalFrameRollback>},
    {"replay", "budgetedReplay74", runDeviceContract<verifyBudgetedReplayFrameTime74>, true},
    {"solar", "solarSlice3And79", runDeviceContract<verifySolarAstronomyAndCoriolis79>, true},
    {"coriolis", "smallAngleCoriolis355", runDeviceContract<verifySmallAngleCoriolis>},
    {"seams", "seamsIdBoundary88To90", runDeviceContract<verifySurfaceSeamsMaterialIdentityAndBoundary88To90>, true},
    {"time", "timeEngine80To86", runDeviceContract<verifyTimeEngineAndRadiativeContracts80To86>, true},
    {"anchor", "anchorSync81And87", runDeviceContract<verifyReplayAnchorAndPostJumpSync81And87>, true},
    {"interior", "interiorSlice41And93", runDeviceContract<verifyInteriorThermalEngineAndCrustGrowth93>, true},
    {"temperature-rate", "temperatureRate158", runDeviceContract<verifyLiveTemperatureRate>},
    {"crust-age", "crustAge167", runDeviceContract<verifyCrustAgePrecision>},
    {"fly-support", "flyFootSupport228", runDeviceContract<verifyFlyFootSupportRate228>},
    {"player", "playerLocomotion110", runDeviceContract<verifyPlayerLocomotionAndCollision110>},
    {"lighting", "lightingShadows", runDeviceContract<verifySurfaceLightingAndCastShadows>},
    {"surface-fresnel", "surfaceFresnel314", runDeviceContract<verifySurfaceMaterialFresnel>},
    {"surface-material-grain", "surfaceMaterialGrain321", runDeviceContract<verifySurfaceMaterialGrain>},
    {"voxel-shadow", "thinVoxelShadow271", runDeviceContract<verifyThinVoxelCasterShadows>},
    {"camera-submergence", "cameraSubmergence290", runDeviceContract<verifyCameraSubmergenceOnRenderedTerrain>},
    {"probe-intersection", "surfaceProbeIntersections345", runDeviceContract<verifySurfaceProbeIntersections>},
    {"surface-quad-capacity", "surfaceQuadCapacity289", runDeviceContract<verifySurfaceQuadCapacity>},
    {"star-sampling", "siderealStarSampling286", runDeviceContract<verifySiderealStarSampling>},
    {"submerged-sky", "submergedSky294", runDeviceContract<verifySubmergedSkyRefraction>},
    {"sky", "skyAndSun126", runDeviceContract<verifySkyDomeAndPhysicalSun126>},
    {"orbital-atmosphere", "orbitalAtmosphere295", runDeviceContract<verifyOrbitalAtmosphereTransport>},
    {"orbital-globe-picking", "orbitalGlobePicking148", runDeviceContract<verifyOrbitalGlobePicking>},
    {"marker-relief", "markerRelief287", runDeviceContract<verifyOrbitalPlayerMarkerOnRenderedRelief>},
    {"horizon-subdivision", "horizonSubdivision292", runDeviceContract<verifyHorizonSubdivisionContinuity>},
    {"compass-marker", "compassMarker278", runDeviceContract<verifyOrbitalPlayerCompassMarker>},
    {"flat-map", "flatMap149", runDeviceContract<verifyFlatMapProjection>},
    {"crust-age-overlay", "crustAgeOverlay327", runDeviceContract<verifyCrustAgeOverlay>},
    {"desktop-map-resize", "desktopMapResize313", runWindowContract<verifyDesktopMapResize>},
    {"desktop-space-input", "desktopSpaceInput326", runWindowContract<verifyDesktopSpaceInput>},
    {"warp", "geologicalWarp97", runDeviceContract<verifyGeologicalWarpOverlaysAndAblation97>, false, "geological"},
    {"surface-bedrock-edit", "surfaceBedrockEdit192", runDeviceContract<verifySurfaceBedrockEditPreservesWater>},
    {"surface-edit-readback", "surfaceEditReadback319", runDeviceContract<verifySurfaceEditReadbackRetry>},
    {"surface-edit-anchor", "surfaceEditAnchor215", runDeviceContract<verifySurfaceEditUsesCommittedAnchor>},
    {"probe-sampling", "probeSampling229", runDeviceContract<verifySurfaceProbeSampling>},
    {"surface-shift-depth", "surfaceShiftDepth169", runDeviceContract<verifySurfaceShiftDepth>},
    {"surface-interior-shift", "surfaceInteriorShift188", runDeviceContract<verifySurfaceInteriorShift>},
    {"surface-ledger-precision", "surfaceLedgerPrecision227", runDeviceContract<verifySurfaceLedgerPrecision>},
    {"surface-edit-composite-ledger", "surfaceEditCompositeLedger354", runDeviceContract<verifySurfaceEditAndCompositeLedgerPrecision>},
    {"near-surface-motion", "nearSurfaceMotion244", runDeviceContract<verifyNearSurfaceMotion>},
    {"submerged-light", "submergedLight285", runDeviceContract<verifySubmergedLight>},
    {"route", "routePersistence113", runDeviceContract<verifyRouteIndependenceAndLocalPersistence113>, false, "route113"},
    {"departure-ledger", "departureLedger237", runDeviceContract<verifyDepartureLedgerSurvivesCancelledShift>},
    {"pass-plan", "productionPassPlan136", runDeviceContract<verifyProductionPassPlanContracts136>},

    {"fast", {}, runDeviceContract<verifyFastPhysicsAndMathContracts>},
    {"surface-film-thermal", {}, runDeviceContract<verifySurfaceFilmThermalDepth>},
    {"landing-replay-warp", {}, runDeviceContract<verifyLandingReplayAcrossOrbitalWarp>},
    {"live-phase-optics", {}, runDeviceContract<verifyLivePhaseOptics>},
    {"orbital-jump", {}, runDeviceContract<verifyOrbitalWarpWorkBudget>},
    {"hud-clock", {}, runDeviceContract<verifyHudSnapshotClock>},
    {"reflux-momentum", {}, runDeviceContract<verifyRefluxMomentum303>},
    {"planet-inspection", {}, runDeviceContract<verifyBlockingPlanetInspectionPreservesAsyncSnapshot>},
    {"surface-rollback", {}, runDeviceContract<verifyInPlaceSurfaceRollback>},
    {"probe-seam", {}, runDeviceContract<verifyProbeHorizonSeamUpload>},
    {"probe-frame", {}, runDeviceContract<verifyProbeReadbackAcrossFramePasses>},
    {"surface-local-reflux", {}, runDeviceContract<verifyLocalSurfaceReflux>},
    {"shoreline", {}, runDeviceContract<verifyShorelineLocomotion203>},
    {"probe-column", {}, runDeviceContract<verifySurfaceProbeColumnMeasurements>},
    {"radiogenic", {}, runDeviceContract<verifyIndependentRadiogenicHeating>},
    {"horizon-lithology", {}, runDeviceContract<verifyHorizonLithology>},
    {"ablation-submission", {}, runDeviceContract<verifyAblationFrameSubmission282>},
    {"ledger", {}, runDeviceContract<verifyBoundedReplayLedger137>},
    {"site-shoreline", {}, runDeviceContract<verifyPersistentSiteShoreline>},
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
        const auto run = suite->runSelected != nullptr ? suite->runSelected : suite->run;
        passed = run(context);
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
