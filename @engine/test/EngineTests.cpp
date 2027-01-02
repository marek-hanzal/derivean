#include "TerrainArchetypeTests.hpp"
#include "branchless-math/BranchlessMathTests.hpp"
#include "brittle-discontinuity/BrittleDiscontinuityTests.hpp"
#include "cache-hints/CacheHintsTests.hpp"
#include "camera/CameraEngineTests.hpp"
#include "concurrency/ConcurrencyTests.hpp"
#include "cpp23-hotpath/Cpp23HotpathTests.hpp"
#include "fast-mathematics/FastMathematicsTests.hpp"
#include "frame-arena/FrameArenaTests.hpp"
#include "frame-profiler/FrameProfilerTests.hpp"
#include "jolt/AsyncCollisionMeshReadbackTests.hpp"
#include "jolt/JoltLifecycleTests.hpp"
#include "jolt/LocalSignedDistanceCollisionTests.hpp"
#include "material-inventory/MaterialInventoryTests.hpp"
#include "multiscale-field/MultiscaleFieldTests.hpp"
#include "planet-persistence/PlanetPersistenceTests.hpp"
#include "planet-poi/PlanetPointOfInterestTests.hpp"
#include "planet-run/PlanetEngineTests.hpp"
#include "planet-view/CausalAttributionAndReliefSharingTests.hpp"
#include "planetary-autopsy/PlanetaryAutopsyTests.hpp"
#include "predictive-streaming/PredictiveStreamingTests.hpp"
#include "regional-landscape/RegionalLandscapeTests.hpp"
#include "sandbox-planet/SandboxPlanetTests.hpp"
#include "slot-map/SlotMapTests.hpp"
#include "stratified-continuum/StratifiedContinuumTests.hpp"
#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"
#include "stratigraphic-subgrid/StratigraphicSubgridTests.hpp"
#include "string-identifier/StringIdentifierTests.hpp"
#include "surface-acoustics/SurfaceAcousticsAndAudioTests.hpp"
#include "surface-anchor-slot/SurfaceAnchorSlotTests.hpp"
#include "surface-explorer/SurfaceAimTeleportTests.hpp"
#include "surface-inspection/SurfaceInspectionTests.hpp"
#include "surface-relief/MovementAndChartHysteresisTests.hpp"
#include "surface-relief/ShorelineSwashOverlayTests.hpp"
#include "surface-relief/UnifiedSurfaceReliefTests.hpp"
#include "surface-relief/WaveFlowAndCollisionPerformanceContracts.hpp"
#include "surface-session/SurfaceSessionLifecycleTests.hpp"
#include "surface-thermal-cycle/SurfaceThermalCycleTests.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "work-queue/WorkQueueTests.hpp"

#include <cstdio>
#include <set>
#include <string>
#include <string_view>
#include <thread>

int main(int argumentCount, char** argumentValues) try {
    using namespace derivean::core::threading;
    std::set<std::string> selectedSuites;
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        if (std::string_view(argumentValues[argumentIndex]) == "--only" && argumentIndex + 1 < argumentCount) {
            selectedSuites.emplace(argumentValues[++argumentIndex]);
        }
    }
    const auto shouldRunSuite = [&](std::string_view suiteName) {
        return selectedSuites.empty() || selectedSuites.contains(std::string(suiteName));
    };

    std::jthread worker([] {
        applyCurrentThreadQualityOfService(ThreadQualityOfService::EfficiencyCore);
        applyCurrentThreadQualityOfService(ThreadQualityOfService::PerformanceCore);
    });
    worker.join();
    const bool camera = !shouldRunSuite("camera") || derivean::engine::test::checkCamera();
    const bool runCacheHints = shouldRunSuite("cacheHints") || selectedSuites.contains("cache-hints");
    const bool cacheHints = !runCacheHints || derivean::engine::test::checkCacheHints();
    const bool firstJoltCycle = !shouldRunSuite("jolt") || derivean::engine::test::checkJoltLifecycle();
    const bool runAsyncCollisionMesh = shouldRunSuite("jolt") || shouldRunSuite("asyncCollisionMesh") ||
                                       selectedSuites.contains("async-collision-mesh");
    const bool registration =
        (!shouldRunSuite("jolt") || (firstJoltCycle && derivean::engine::test::checkJoltLifecycle() &&
                                     derivean::engine::test::checkLocalSignedDistanceCollisionAndRockMeshes())) &&
        (!runAsyncCollisionMesh || derivean::engine::test::checkAsyncCollisionMeshReadbackPipeline());
    const bool queue = !shouldRunSuite("queue") || derivean::engine::test::checkWorkQueue();
    const bool concurrencySuite = !shouldRunSuite("concurrency") || derivean::engine::test::checkConcurrency();
    const bool runFrameArena = shouldRunSuite("frameArena") || selectedSuites.contains("frame-arena");
    const bool frameArena = !runFrameArena || derivean::engine::test::checkFrameArena();
    const bool runFrameProfiler = shouldRunSuite("frameProfiler") || selectedSuites.contains("frame-profiler");
    const bool frameProfiler = !runFrameProfiler || derivean::engine::test::checkFrameProfiler();
    const bool planetEngine = !shouldRunSuite("planet") || derivean::engine::test::checkPlanetEngine();
    const bool planetPersistence =
        !shouldRunSuite("planetPersistence") || derivean::engine::test::checkPlanetPersistence();
    const bool unifiedRelief = !shouldRunSuite("unifiedRelief") || derivean::engine::test::checkUnifiedSurfaceRelief();
    const bool shorelineSwash =
        !shouldRunSuite("shorelineSwash") || (derivean::engine::test::checkShorelineSwashOverlayContracts() &&
                                              derivean::engine::test::checkWaveFlowAndCollisionPerformanceContracts());
    const bool pointsOfInterest = !shouldRunSuite("poi") || derivean::engine::test::checkPlanetPointsOfInterest();
    const bool movement =
        !shouldRunSuite("movement") || derivean::engine::test::checkTwoRegimeMovementAndChartHysteresis();
    const bool runSurfaceAimTeleport =
        shouldRunSuite("surface-aim-teleport") || selectedSuites.contains("surfaceAimTeleport");
    const bool surfaceAimTeleport = !runSurfaceAimTeleport || derivean::engine::test::checkSurfaceAimTeleport();
    const bool runSurfaceInspection =
        shouldRunSuite("surfaceInspection") || selectedSuites.contains("surface-inspection");
    const bool surfaceInspection = !runSurfaceInspection || derivean::engine::test::checkSurfaceInspection();
    const bool causalAttribution =
        !shouldRunSuite("causalAttribution") || derivean::engine::test::checkCausalAttributionAndReliefSharing();
    const bool runRegionalLandscape =
        shouldRunSuite("regionalLandscape") || selectedSuites.contains("regional-landscape");
    const bool regionalLandscape = !runRegionalLandscape || derivean::engine::test::runRegionalLandscapeTests();
    const bool stratifiedContinuum =
        !shouldRunSuite("stratifiedContinuum") || derivean::engine::test::checkStratifiedContinuum();
    const bool stratifiedDaytimeCoupling =
        !shouldRunSuite("stratifiedDaytimeCoupling") || derivean::engine::test::checkStratifiedDaytimeCoupling();
    const bool surfaceSession =
        !shouldRunSuite("surfaceSession") || derivean::engine::test::checkSurfaceSessionLifecycleAndConcurrency();
    const bool runSurfaceThermalCycle =
        shouldRunSuite("surfaceThermalCycle") || selectedSuites.contains("surface-thermal-cycle");
    const bool surfaceThermalCycle = !runSurfaceThermalCycle || derivean::engine::test::checkSurfaceThermalCycle();
    const bool brittleDiscontinuity =
        !shouldRunSuite("brittleDiscontinuity") || derivean::engine::test::checkBrittleDiscontinuity();
    const bool runMultiscaleField = shouldRunSuite("multiscaleField") || selectedSuites.contains("multiscale-field");
    const bool multiscaleField = !runMultiscaleField || derivean::engine::test::checkMultiscaleField();
    const bool stratigraphicSubgrid =
        !shouldRunSuite("stratigraphicSubgrid") || derivean::engine::test::checkStratigraphicSubgrid();
    const bool runTerrainArchetypes =
        shouldRunSuite("terrain-archetypes") || selectedSuites.contains("terrainArchetypes");
    const bool terrainArchetypes = !runTerrainArchetypes || derivean::engine::test::checkTerrainArchetypes();
    const bool runSandboxPlanet = shouldRunSuite("sandbox-planet") || selectedSuites.contains("sandboxPlanet");
    const bool sandboxPlanet = !runSandboxPlanet || derivean::engine::test::checkSandboxPlanet();
    const bool runSurfaceAnchorSlot =
        shouldRunSuite("surfaceAnchorSlot") || selectedSuites.contains("surface-anchor-slot");
    const bool surfaceAnchorSlot = !runSurfaceAnchorSlot || derivean::engine::test::checkSurfaceAnchorSlots();
    const bool runMaterialInventory =
        shouldRunSuite("materialInventory") || selectedSuites.contains("material-inventory");
    const bool materialInventory = !runMaterialInventory || derivean::engine::test::checkMaterialInventory();
    const bool runFastMathematics = shouldRunSuite("fastMathematics") || selectedSuites.contains("fast-mathematics");
    const bool fastMathematics = !runFastMathematics || derivean::engine::test::checkFastMathematics();
    const bool runBranchlessMath = shouldRunSuite("branchlessMath") || selectedSuites.contains("branchless-math");
    const bool branchlessMath = !runBranchlessMath || derivean::engine::test::checkBranchlessMath();
    const bool runCpp23Hotpath = shouldRunSuite("cpp23Hotpath") || selectedSuites.contains("cpp23-hotpath");
    const bool cpp23Hotpath = !runCpp23Hotpath || derivean::engine::test::checkCpp23HotpathPrimitivesAndBenchmarks();
    const bool runStringIdentifier = shouldRunSuite("stringIdentifier") || selectedSuites.contains("string-identifier");
    const bool stringIdentifier = !runStringIdentifier || derivean::engine::test::checkStringIdentifiers();
    const bool runSlotMap = shouldRunSuite("slotMap") || selectedSuites.contains("slot-map");
    const bool slotMap = !runSlotMap || derivean::engine::test::checkSlotMap();
    const bool runPredictiveStreaming =
        shouldRunSuite("predictiveStreaming") || selectedSuites.contains("predictive-streaming");
    const bool predictiveStreaming = !runPredictiveStreaming || derivean::engine::test::checkPredictiveStreaming();
    const bool runSurfaceAcoustics =
        shouldRunSuite("surfaceAcoustics") || selectedSuites.contains("surface-acoustics") ||
        selectedSuites.contains("proceduralAudio") || selectedSuites.contains("procedural-audio");
    const bool surfaceAcoustics = !runSurfaceAcoustics || derivean::engine::test::checkSurfaceAcousticsAndAudio();
    const bool planetaryAutopsy =
        !selectedSuites.contains("planetaryAutopsy") || derivean::engine::test::checkPlanetaryAutopsy();
    std::printf(
        "Engine tests | camera=%s cacheHints=%s jolt=%s queue=%s concurrency=%s frameArena=%s frameProfiler=%s "
        "planet=%s "
        "planetPersistence=%s "
        "unifiedRelief=%s "
        "shorelineSwash=%s poi=%s "
        "movement=%s surfaceAimTeleport=%s surfaceInspection=%s causalAttribution=%s "
        "regionalLandscape=%s stratifiedContinuum=%s stratifiedDaytimeCoupling=%s surfaceSession=%s "
        "surfaceThermalCycle=%s "
        "brittleDiscontinuity=%s multiscaleField=%s stratigraphicSubgrid=%s "
        "terrainArchetypes=%s sandboxPlanet=%s surfaceAnchorSlot=%s materialInventory=%s fastMathematics=%s "
        "branchlessMath=%s cpp23Hotpath=%s stringIdentifier=%s slotMap=%s predictiveStreaming=%s "
        "surfaceAcoustics=%s planetaryAutopsy=%s\n",
        camera ? "PASS" : "FAIL", cacheHints ? "PASS" : "FAIL", registration ? "PASS" : "FAIL", queue ? "PASS" : "FAIL",
        concurrencySuite ? "PASS" : "FAIL", frameArena ? "PASS" : "FAIL", frameProfiler ? "PASS" : "FAIL",
        planetEngine ? "PASS" : "FAIL", planetPersistence ? "PASS" : "FAIL", unifiedRelief ? "PASS" : "FAIL",
        shorelineSwash ? "PASS" : "FAIL", pointsOfInterest ? "PASS" : "FAIL", movement ? "PASS" : "FAIL",
        surfaceAimTeleport ? "PASS" : "FAIL", surfaceInspection ? "PASS" : "FAIL", causalAttribution ? "PASS" : "FAIL",
        regionalLandscape ? "PASS" : "FAIL", stratifiedContinuum ? "PASS" : "FAIL",
        stratifiedDaytimeCoupling ? "PASS" : "FAIL", surfaceSession ? "PASS" : "FAIL",
        surfaceThermalCycle ? "PASS" : "FAIL", brittleDiscontinuity ? "PASS" : "FAIL",
        multiscaleField ? "PASS" : "FAIL", stratigraphicSubgrid ? "PASS" : "FAIL", terrainArchetypes ? "PASS" : "FAIL",
        sandboxPlanet ? "PASS" : "FAIL", surfaceAnchorSlot ? "PASS" : "FAIL", materialInventory ? "PASS" : "FAIL",
        fastMathematics ? "PASS" : "FAIL", branchlessMath ? "PASS" : "FAIL", cpp23Hotpath ? "PASS" : "FAIL",
        stringIdentifier ? "PASS" : "FAIL", slotMap ? "PASS" : "FAIL", predictiveStreaming ? "PASS" : "FAIL",
        surfaceAcoustics ? "PASS" : "FAIL", planetaryAutopsy ? "PASS" : "FAIL");
    return (camera && cacheHints && registration && queue && concurrencySuite && frameArena && frameProfiler &&
            planetEngine && planetPersistence && unifiedRelief && shorelineSwash && pointsOfInterest && movement &&
            surfaceAimTeleport && surfaceInspection && causalAttribution && regionalLandscape && stratifiedContinuum &&
            stratifiedDaytimeCoupling && surfaceSession && surfaceThermalCycle && brittleDiscontinuity &&
            multiscaleField && stratigraphicSubgrid && terrainArchetypes && sandboxPlanet && surfaceAnchorSlot &&
            materialInventory && fastMathematics && branchlessMath && cpp23Hotpath && stringIdentifier && slotMap &&
            predictiveStreaming && surfaceAcoustics && planetaryAutopsy)
               ? 0
               : 1;
} catch (...) {
    return 1;
}
