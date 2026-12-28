#include "brittle-discontinuity/BrittleDiscontinuityTests.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "dual-contouring/DualContouringTests.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "mesoscale-incision/MesoscaleIncisionTests.hpp"
#include "planet-poi/PlanetPointOfInterestTests.hpp"
#include "planet-run/PlanetEngineTests.hpp"
#include "planet-view/CausalAttributionAndReliefSharingTests.hpp"
#include "planet-view/PlanetViewZoomAndMarkerTests.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "regional-landscape/RegionalLandscapeTests.hpp"
#include "surface-explorer/SurfaceAimTeleportTests.hpp"
#include "surface-relief/MovementAndChartHysteresisTests.hpp"
#include "surface-relief/ShorelineSwashOverlayTests.hpp"
#include "surface-relief/UnifiedSurfaceReliefTests.hpp"
#include "surface-relief/WaveFlowAndCollisionPerformanceContracts.hpp"
#include "surface-session/SurfaceSessionLifecycleTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTests.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "work-queue/WorkQueueTests.hpp"

#include <Jolt/Core/Factory.h>
#include <Jolt/Jolt.h>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <set>
#include <string>
#include <string_view>
#include <thread>

namespace {

bool verifyNaturalGrabDrag(const derivean::engine::planetView::View& startView) {
    using namespace derivean::engine::camera;
    using namespace derivean::engine::planetView;

    const OrbitalBasis initialBasis = computeOrbitalBasis(startView.orbitalOrientation);
    const glm::vec3 grabbedSurfacePoint = glm::vec3(initialBasis.backDirection) * orbitalGlobeRenderRadius;

    const auto projectPoint = [](const View& view, const glm::vec3& worldPoint) {
        const CameraState state = toCameraState(view);
        const glm::mat4 projection =
            computeReversedZProjectionMatrix(state.verticalFieldOfViewRadians, 1.5f, orbitalGlobeNearPlaneDistanceUnits,
                                             orbitalGlobeFarPlaneDistanceUnits);
        const glm::vec4 clip = projection * computeCameraViewMatrix(state) * glm::vec4(worldPoint, 1.0f);
        return glm::vec2{clip.x / clip.w, clip.y / clip.w};
    };

    // Drag right (+horizontal): surface point under cursor must move right (+NDC X).
    const View draggedRight = rotateView(startView, 0.15, 0.0);
    const glm::vec2 rightScreen = projectPoint(draggedRight, grabbedSurfacePoint);
    if (!(rightScreen.x > 0.05f && std::abs(rightScreen.y) < 1.0e-3f)) {
        return false;
    }

    // Drag down (+vertical): surface point under cursor must move down (-NDC Y).
    const View draggedDown = rotateView(startView, 0.0, 0.15);
    const glm::vec2 downScreen = projectPoint(draggedDown, grabbedSurfacePoint);
    return downScreen.y < -0.05f && std::abs(downScreen.x) < 1.0e-3f;
}

bool verifyTelephotoFieldOfViewAndCoverFlatMap() {
    using namespace derivean::engine::camera;
    using namespace derivean::engine::planetView;

    const View defaultView{};
    const CameraState defaultCamera = toCameraState(defaultView);
    constexpr float expectedVerticalFieldOfViewRadians = 32.0f * std::numbers::pi_v<float> / 180.0f;
    if (!defaultView.daylight || !defaultCamera.orbitalDaylightEnabled ||
        std::abs(defaultCamera.verticalFieldOfViewRadians - expectedVerticalFieldOfViewRadians) > 1.0e-5f ||
        std::abs(defaultCamera.orbitalDistanceUnits - defaultOrbitalDistanceUnits) > 1.0e-4f) {
        return false;
    }

    // Planet silhouette fills ~53.5% of viewport height at zoom = 1.0 while cutting 16:9 edge Moon stretch.
    const float tangentHalfNew = std::tan(0.5f * defaultCamera.verticalFieldOfViewRadians);
    const float tangentHalfOld = std::tan(0.5f * (62.0f * std::numbers::pi_v<float> / 180.0f));
    const float distanceRatio = defaultCamera.orbitalDistanceUnits / orbitalGlobeRenderRadius;
    const float planetNormalizedRadius = 1.0f / (std::sqrt(distanceRatio * distanceRatio - 1.0f) * tangentHalfNew);
    const float aspectWide = 16.0f / 9.0f;
    const float edgeNormalizedDeviceHorizontal = 0.85f;
    const float newEdgeMoonAspect = std::hypot(1.0f, edgeNormalizedDeviceHorizontal * aspectWide * tangentHalfNew);
    const float oldEdgeMoonAspect = std::hypot(1.0f, edgeNormalizedDeviceHorizontal * aspectWide * tangentHalfOld);
    if (!(planetNormalizedRadius > 0.50f && planetNormalizedRadius < 0.58f && newEdgeMoonAspect < 1.10f &&
          oldEdgeMoonAspect > 1.34f && newEdgeMoonAspect < oldEdgeMoonAspect - 0.24f)) {
        return false;
    }

    // 2:1 flat map "cover" framing: scaleX >= 1, scaleY >= 1, exact 2:1 ratio, zero pole void across all aspects.
    for (const float aspectRatio : {4.0f / 3.0f, 16.0f / 10.0f, 16.0f / 9.0f, 2.0f, 21.0f / 9.0f}) {
        const glm::vec2 baseScale = computeOrbitalFlatMapScale(aspectRatio, 1.0f);
        const float aspectProduct = (baseScale.x / baseScale.y) * aspectRatio;
        if (!(baseScale.x >= 1.0f - 1.0e-6f && baseScale.y >= 1.0f - 1.0e-6f &&
              std::abs(aspectProduct - 2.0f) < 1.0e-4f)) {
            return false;
        }
        const float clampedPole = clampOrbitalFlatMapCenterLatitude(std::numbers::pi_v<float>, baseScale.y);
        const float topLatitudeRadians = clampedPole + (std::numbers::pi_v<float> * 0.5f) / baseScale.y;
        if (std::abs(topLatitudeRadians - std::numbers::pi_v<float> * 0.5f) > 1.0e-4f) {
            return false;
        }
    }
    return true;
}

bool checkCamera() {
    using namespace derivean::engine::camera;
    using namespace derivean::engine::planetView;
    if (!verifyTelephotoFieldOfViewAndCoverFlatMap() ||
        !derivean::engine::test::verifyPlanetViewDefaultsDeepZoomAndMarkers()) {
        return false;
    }
    const CameraState camera{};
    const auto ray = computeCameraRayFromNormalizedScreen(camera, 1.5f, 0.5f, 0.5f);
    const auto view = computeCameraViewMatrix(camera);
    const auto projection = computeReversedZProjectionMatrix(camera.verticalFieldOfViewRadians, 1.5f, 1.0f, 100.0f);
    const auto depth = [&](float distance) {
        const auto clip = projection * glm::vec4(0.0f, 0.0f, -distance, 1.0f);
        return clip.z / clip.w;
    };
    constexpr float tolerance = 0.00001f;
    if (!(glm::length(ray.origin + camera.orbitalDistanceUnits * ray.directionUnit) < tolerance &&
          glm::length(glm::vec3(view * glm::vec4(ray.origin, 1.0f))) < tolerance &&
          std::abs(depth(1.0f) - 1.0f) < tolerance && std::abs(depth(100.0f)) < tolerance)) {
        return false;
    }

    // Unconstrained 360-degree trackball orbit across both North and South poles with zero gimbal lock.
    View orbit = resetViewCamera(View{});
    if (!verifyNaturalGrabDrag(orbit)) {
        return false;
    }

    double maximumBackY = -2.0;
    double minimumBackY = 2.0;
    double minimumUpY = 2.0;
    bool checkedInvertedDrag = false;
    constexpr int stepCount = 36;
    const double stepAngle = (2.0 * std::numbers::pi) / static_cast<double>(stepCount);
    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        orbit = rotateView(orbit, 0.0, stepAngle);
        const OrbitalBasis basis = computeOrbitalBasis(orbit.orbitalOrientation);
        const double rightLength = glm::length(basis.rightDirection);
        const double upLength = glm::length(basis.upDirection);
        const double backLength = glm::length(basis.backDirection);
        const double orthogonality = std::abs(glm::dot(basis.rightDirection, basis.upDirection)) +
                                     std::abs(glm::dot(basis.rightDirection, basis.backDirection)) +
                                     std::abs(glm::dot(basis.upDirection, basis.backDirection));
        const double handedness = glm::dot(glm::cross(basis.rightDirection, basis.upDirection), basis.backDirection);
        if (std::abs(rightLength - 1.0) > 1.0e-9 || std::abs(upLength - 1.0) > 1.0e-9 ||
            std::abs(backLength - 1.0) > 1.0e-9 || orthogonality > 1.0e-9 || handedness < 1.0 - 1.0e-9) {
            return false;
        }
        maximumBackY = std::max(maximumBackY, basis.backDirection.y);
        minimumBackY = std::min(minimumBackY, basis.backDirection.y);
        minimumUpY = std::min(minimumUpY, basis.upDirection.y);
        if (basis.upDirection.y < -0.95 && !checkedInvertedDrag) {
            if (!verifyNaturalGrabDrag(orbit)) {
                return false;
            }
            checkedInvertedDrag = true;
        }
    }
    const OrbitalBasis loopedBasis = computeOrbitalBasis(orbit.orbitalOrientation);
    if (!(maximumBackY > 0.99 && minimumBackY < -0.99 && minimumUpY < -0.99 && checkedInvertedDrag &&
          glm::length(loopedBasis.backDirection - glm::dvec3{1.0, 0.0, 0.0}) < 1.0e-8 &&
          glm::length(loopedBasis.upDirection - glm::dvec3{0.0, 1.0, 0.0}) < 1.0e-8)) {
        return false;
    }

    // Multi-axis rotation followed by Reset cleanly restores upright Prime Meridian framing and default zoom.
    orbit = rotateView(orbit, 0.9, 2.3);
    orbit = zoomView(orbit, 3.0);
    const View reset = resetViewCamera(orbit);
    const OrbitalBasis resetBasis = computeOrbitalBasis(reset.orbitalOrientation);
    return std::abs(reset.zoom - 1.0) < 1.0e-9 &&
           glm::length(resetBasis.backDirection - glm::dvec3{1.0, 0.0, 0.0}) < 1.0e-9 &&
           glm::length(resetBasis.upDirection - glm::dvec3{0.0, 1.0, 0.0}) < 1.0e-9 &&
           glm::length(resetBasis.rightDirection - glm::dvec3{0.0, 0.0, -1.0}) < 1.0e-9;
}

bool checkJolt() {
    {
        derivean::engine::jolt::JoltLibrary library;
        if (!JPH::Factory::sInstance || JPH::Factory::sInstance->GetAllClasses().empty()) {
            return false;
        }
    }
    return JPH::Factory::sInstance == nullptr;
}

} // namespace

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
    const bool camera = !shouldRunSuite("camera") || checkCamera();
    const bool firstJoltCycle = !shouldRunSuite("jolt") || checkJolt();
    const bool registration = !shouldRunSuite("jolt") || (firstJoltCycle && checkJolt());
    const bool queue = !shouldRunSuite("queue") || derivean::engine::test::checkWorkQueue();
    const bool planetEngine = !shouldRunSuite("planet") || derivean::engine::test::checkPlanetEngine();
    const bool unifiedRelief = !shouldRunSuite("unifiedRelief") || derivean::engine::test::checkUnifiedSurfaceRelief();
    const bool shorelineSwash =
        !shouldRunSuite("shorelineSwash") || (derivean::engine::test::checkShorelineSwashOverlayContracts() &&
                                              derivean::engine::test::checkWaveFlowAndCollisionPerformanceContracts());
    const bool pointsOfInterest = !shouldRunSuite("poi") || derivean::engine::test::checkPlanetPointsOfInterest();
    const bool dualContouring = !shouldRunSuite("dualContouring") || derivean::engine::test::checkDualContouring();
    const bool movement =
        !shouldRunSuite("movement") || derivean::engine::test::checkTwoRegimeMovementAndChartHysteresis();
    const bool surfaceAimTeleport =
        !shouldRunSuite("surfaceAimTeleport") || derivean::engine::test::checkSurfaceAimTeleport();
    const bool causalAttribution =
        !shouldRunSuite("causalAttribution") || derivean::engine::test::checkCausalAttributionAndReliefSharing();
    const bool volumetricTerrain =
        !shouldRunSuite("volumetricTerrain") || derivean::engine::test::checkSurfaceVolumetricTerrain();
    const bool regionalLandscape =
        !shouldRunSuite("regionalLandscape") || derivean::engine::test::runRegionalLandscapeTests();
    const bool surfaceSession =
        !shouldRunSuite("surfaceSession") || derivean::engine::test::checkSurfaceSessionLifecycleAndConcurrency();
    const bool brittleDiscontinuity =
        !shouldRunSuite("brittleDiscontinuity") || derivean::engine::test::checkBrittleDiscontinuity();
    const bool mesoscaleIncision =
        !shouldRunSuite("mesoscaleIncision") || derivean::engine::test::checkMesoscaleIncision();
    std::printf("Engine tests | camera=%s jolt=%s queue=%s planet=%s unifiedRelief=%s shorelineSwash=%s poi=%s "
                "dualContouring=%s movement=%s surfaceAimTeleport=%s causalAttribution=%s volumetricTerrain=%s "
                "regionalLandscape=%s surfaceSession=%s brittleDiscontinuity=%s mesoscaleIncision=%s\n",
                camera ? "PASS" : "FAIL", registration ? "PASS" : "FAIL", queue ? "PASS" : "FAIL",
                planetEngine ? "PASS" : "FAIL", unifiedRelief ? "PASS" : "FAIL", shorelineSwash ? "PASS" : "FAIL",
                pointsOfInterest ? "PASS" : "FAIL", dualContouring ? "PASS" : "FAIL", movement ? "PASS" : "FAIL",
                surfaceAimTeleport ? "PASS" : "FAIL", causalAttribution ? "PASS" : "FAIL",
                volumetricTerrain ? "PASS" : "FAIL", regionalLandscape ? "PASS" : "FAIL",
                surfaceSession ? "PASS" : "FAIL", brittleDiscontinuity ? "PASS" : "FAIL",
                mesoscaleIncision ? "PASS" : "FAIL");
    return (camera && registration && queue && planetEngine && unifiedRelief && shorelineSwash && pointsOfInterest &&
            dualContouring && movement && surfaceAimTeleport && causalAttribution && volumetricTerrain &&
            regionalLandscape && surfaceSession && brittleDiscontinuity && mesoscaleIncision)
               ? 0
               : 1;
} catch (...) {
    return 1;
}
