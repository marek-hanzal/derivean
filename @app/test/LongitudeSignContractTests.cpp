// Cohesive end-to-end contract tests for issue #138: East-positive longitude parity across orbital flat map raycast,
// 3D globe camera rays, antimeridian/dateline crossing (+/-180 deg), ENU walking, GPU landing transition, HUD display, and physical default spawn preservation (357 lines).
#include "LongitudeSignContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "math/type/Vector3Double.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/ElementDocument.h>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <string>

namespace derivean::application::test {

namespace {

double wrapSignedAngleDifferenceDegrees(double firstDegrees, double secondDegrees) noexcept {
    return std::remainder(firstDegrees - secondDegrees, 360.0);
}

bool readHudElementText(const char* elementIdentifier, std::string& outputText) {
    Rml::Context* context = Rml::GetContext("derivean-diagnostics-overlay");
    if (context == nullptr || context->GetNumDocuments() <= 0) {
        return false;
    }
    Rml::ElementDocument* document = context->GetDocument(0);
    if (document == nullptr) {
        return false;
    }
    Rml::Element* element = document->GetElementById(elementIdentifier);
    if (element == nullptr) {
        return false;
    }
    outputText = element->GetInnerRML();
    return true;
}

} // namespace

bool verifyLongitudeSignFastContracts138(
    const engine::world::SimulationWorldState& initialDefaultWorld
) {
    using namespace derivean::simulation;
    constexpr double degreesToRadians = std::numbers::pi / 180.0;
    constexpr float viewportAspectRatio = 16.0f / 10.0f;

    // 1. Exact #138 reproduction: orbital flat map centered at +90 deg East and -90 deg West.
    const auto eastCenterHit = engine::globe::raycastOrbitalFlatMap(
        0.5f, 0.5f, viewportAspectRatio, static_cast<float>(90.0 * degreesToRadians), 0.0f, 1.0f
    );
    const auto westCenterHit = engine::globe::raycastOrbitalFlatMap(
        0.5f, 0.5f, viewportAspectRatio, static_cast<float>(-90.0 * degreesToRadians), 0.0f, 1.0f
    );
    if (!eastCenterHit.hasValidHit || !westCenterHit.hasValidHit) {
        std::fprintf(stderr, "[test-gpu] FAILED (#138 +/-90 flat map center raycast missed)\n");
        return false;
    }
    const auto eastCenterGeographic = sphere::computeGeographicCoordinatesDegrees(eastCenterHit.unitDirection);
    const auto westCenterGeographic = sphere::computeGeographicCoordinatesDegrees(westCenterHit.unitDirection);
    if (std::abs(eastCenterHit.unitDirection.coordinateZ + 1.0) > 1.0e-5 ||
        std::abs(eastCenterGeographic.longitudeDegrees - 90.0) > 1.0e-3 ||
        std::abs(westCenterHit.unitDirection.coordinateZ - 1.0) > 1.0e-5 ||
        std::abs(westCenterGeographic.longitudeDegrees + 90.0) > 1.0e-3) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#138 +/-90 flat map): east=(z=%.6f lon=%.6f) west=(z=%.6f lon=%.6f)\n",
            eastCenterHit.unitDirection.coordinateZ,
            eastCenterGeographic.longitudeDegrees,
            westCenterHit.unitDirection.coordinateZ,
            westCenterGeographic.longitudeDegrees
        );
        return false;
    }

    // 2. Round-trip matrix across +/-90 deg, mid-latitudes, and antimeridian/dateline crossing (+/-180 deg).
    struct FlatMapRoundTripCase {
        double centerLongitudeDegrees;
        double centerLatitudeDegrees;
        float mapZoom;
        double targetLatitudeDegrees;
        double targetLongitudeDegrees;
    };
    constexpr FlatMapRoundTripCase roundTripCases[] = {
        {0.0, 0.0, 1.0f, 0.0, 90.0},
        {0.0, 0.0, 1.0f, 0.0, -90.0},
        {0.0, 0.0, 1.0f, 14.0, -22.0},
        {90.0, 0.0, 2.0f, 35.0, 120.0},
        {-90.0, 0.0, 2.0f, -35.0, -120.0},
        {170.0, 0.0, 2.0f, 0.0, 180.0},
        {170.0, 0.0, 2.0f, 12.5, -170.0},
        {-170.0, 0.0, 2.0f, -12.5, 170.0},
        {179.0, 0.0, 4.0f, 20.0, -179.5},
        {-179.0, 0.0, 4.0f, -20.0, 179.5},
    };
    for (const FlatMapRoundTripCase& testCase : roundTripCases) {
        const glm::vec2 mapScale = engine::globe::computeOrbitalFlatMapScale(viewportAspectRatio, testCase.mapZoom);
        const double relativeEastDegrees =
            wrapSignedAngleDifferenceDegrees(testCase.targetLongitudeDegrees, testCase.centerLongitudeDegrees);
        const double relativeLatitudeDegrees = testCase.targetLatitudeDegrees - testCase.centerLatitudeDegrees;
        const double normalizedDeviceCoordinateX = (relativeEastDegrees / 180.0) * static_cast<double>(mapScale.x);
        const double normalizedDeviceCoordinateY = (relativeLatitudeDegrees / 90.0) * static_cast<double>(mapScale.y);
        const float normalizedScreenX = static_cast<float>((normalizedDeviceCoordinateX + 1.0) * 0.5);
        const float normalizedScreenY = static_cast<float>((1.0 - normalizedDeviceCoordinateY) * 0.5);

        const auto flatMapHit = engine::globe::raycastOrbitalFlatMap(
            normalizedScreenX,
            normalizedScreenY,
            viewportAspectRatio,
            static_cast<float>(testCase.centerLongitudeDegrees * degreesToRadians),
            static_cast<float>(testCase.centerLatitudeDegrees * degreesToRadians),
            testCase.mapZoom
        );
        const math::Vector3Double expectedDirection =
            sphere::computeDirectionFromGeographicDegrees(testCase.targetLatitudeDegrees, testCase.targetLongitudeDegrees);
        const auto recoveredCoordinates = sphere::computeGeographicCoordinatesDegrees(flatMapHit.unitDirection);
        const double directionDotProduct = math::computeDotProduct(flatMapHit.unitDirection, expectedDirection);
        const double latitudeErrorDegrees = std::abs(recoveredCoordinates.latitudeDegrees - testCase.targetLatitudeDegrees);
        const double longitudeErrorDegrees =
            std::abs(wrapSignedAngleDifferenceDegrees(recoveredCoordinates.longitudeDegrees, testCase.targetLongitudeDegrees));
        if (!flatMapHit.hasValidHit || directionDotProduct < 1.0 - 1.0e-8 ||
            latitudeErrorDegrees > 1.0e-3 || longitudeErrorDegrees > 1.0e-3) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#138 flat map round-trip): target=(%.2f, %.2f) center=(%.2f, %.2f) got=(%.4f, %.4f) dot=%.12f\n",
                testCase.targetLatitudeDegrees,
                testCase.targetLongitudeDegrees,
                testCase.centerLatitudeDegrees,
                testCase.centerLongitudeDegrees,
                recoveredCoordinates.latitudeDegrees,
                recoveredCoordinates.longitudeDegrees,
                directionDotProduct
            );
            return false;
        }
    }

    // 3. Conscious preservation of the physical default spawn site (14 deg N, 22 deg W in East-positive ECEF).
    const double expectedDefaultLatitudeRadians = 14.0 * degreesToRadians;
    const double expectedDefaultWestAngleRadians = 22.0 * degreesToRadians;
    const math::Vector3Double expectedPhysicalDefaultSpawnDirection{
        std::cos(expectedDefaultLatitudeRadians) * std::cos(expectedDefaultWestAngleRadians),
        std::sin(expectedDefaultLatitudeRadians),
        std::cos(expectedDefaultLatitudeRadians) * std::sin(expectedDefaultWestAngleRadians),
    };
    const double defaultSpawnDirectionError = math::computeVectorLength(
        math::subtractVectors(initialDefaultWorld.surfaceAnchor.anchorDirection, expectedPhysicalDefaultSpawnDirection)
    );
    const auto defaultSpawnFlatMapHit = engine::globe::raycastOrbitalFlatMap(
        0.5f,
        0.5f,
        viewportAspectRatio,
        static_cast<float>(-22.0 * degreesToRadians),
        static_cast<float>(14.0 * degreesToRadians),
        1.0f
    );
    const std::uint32_t defaultSpawnFlatMapCellIndex =
        sphere::locateVoronoiCell(initialDefaultWorld.planetGrid, defaultSpawnFlatMapHit.unitDirection);
    if (defaultSpawnDirectionError > 1.0e-14 ||
        std::abs(initialDefaultWorld.surfaceAnchor.latitudeDegrees - 14.0) > 1.0e-12 ||
        std::abs(initialDefaultWorld.surfaceAnchor.longitudeDegrees + 22.0) > 1.0e-12 ||
        defaultSpawnFlatMapCellIndex != initialDefaultWorld.surfaceAnchor.hostingPlanetCellIndex) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#138 default spawn preservation): dirErr=%.3e lat=%.6f lon=%.6f cell=%u flatCell=%u\n",
            defaultSpawnDirectionError,
            initialDefaultWorld.surfaceAnchor.latitudeDegrees,
            initialDefaultWorld.surfaceAnchor.longitudeDegrees,
            initialDefaultWorld.surfaceAnchor.hostingPlanetCellIndex,
            defaultSpawnFlatMapCellIndex
        );
        return false;
    }

    // 4. ENU walking across +/-90 deg and across the antimeridian (+/-180 deg) plus 3D globe right=East / left=West.
    const auto ninetyEastAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
        initialDefaultWorld.planetGrid, sphere::computeDirectionFromGeographicDegrees(0.0, 90.0)
    );
    const auto walkedEastFromNinety =
        engine::voxel::advanceSurfaceAnchorByLocalMeters(initialDefaultWorld.planetGrid, ninetyEastAnchor, 50000.0, 0.0);
    const auto walkedWestFromNinety =
        engine::voxel::advanceSurfaceAnchorByLocalMeters(initialDefaultWorld.planetGrid, ninetyEastAnchor, -50000.0, 0.0);
    const auto nearDatelineAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
        initialDefaultWorld.planetGrid, sphere::computeDirectionFromGeographicDegrees(0.0, 179.95)
    );
    const auto crossedDatelineEastAnchor =
        engine::voxel::advanceSurfaceAnchorByLocalMeters(initialDefaultWorld.planetGrid, nearDatelineAnchor, 15000.0, 0.0);
    const auto returnedAcrossDatelineAnchor =
        engine::voxel::advanceSurfaceAnchorByLocalMeters(initialDefaultWorld.planetGrid, crossedDatelineEastAnchor, -15000.0, 0.0);

    engine::camera::CameraState globeCamera{};
    globeCamera.orbitalAzimuthRadians = 0.0f;
    globeCamera.orbitalElevationRadians = 0.0f;
    globeCamera.orbitalDistanceUnits = 26.0f;
    const auto rightGlobeRay = engine::camera::computeCameraRayFromNormalizedScreen(
        globeCamera, engine::camera::ViewMode::OrbitalGlobe, viewportAspectRatio, 0.60f, 0.50f
    );
    const auto leftGlobeRay = engine::camera::computeCameraRayFromNormalizedScreen(
        globeCamera, engine::camera::ViewMode::OrbitalGlobe, viewportAspectRatio, 0.40f, 0.50f
    );
    const auto east = sphere::computeDirectionFromGeographicDegrees(0.0, 90.0);
    const auto eastComponent = [&east](const engine::camera::CameraRay& ray) {
        return east.coordinateX * ray.directionUnit.x + east.coordinateY * ray.directionUnit.y +
            east.coordinateZ * ray.directionUnit.z;
    };
    const double rightEastComponent = eastComponent(rightGlobeRay);
    const double leftEastComponent = eastComponent(leftGlobeRay);
    if (walkedEastFromNinety.longitudeDegrees <= 90.4 ||
        walkedWestFromNinety.longitudeDegrees >= 89.6 ||
        crossedDatelineEastAnchor.longitudeDegrees >= -179.5 ||
        std::abs(returnedAcrossDatelineAnchor.longitudeDegrees - 179.95) > 1.0e-4 ||
        rightEastComponent <= 0.0 || leftEastComponent >= 0.0) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#138 ENU/dateline/globe): 90E(+50km=%.4f -50km=%.4f) dateline=(%.4f -> %.4f) globe ray east components=(R=%.3f L=%.3f)\n",
            walkedEastFromNinety.longitudeDegrees,
            walkedWestFromNinety.longitudeDegrees,
            crossedDatelineEastAnchor.longitudeDegrees,
            returnedAcrossDatelineAnchor.longitudeDegrees,
            rightEastComponent,
            leftEastComponent
        );
        return false;
    }

    return true;
}

bool verifyLongitudeSignConsistency138(
    const render::device::GraphicsDevice& graphicsDevice
) {
    using namespace derivean::simulation;
    constexpr double degreesToRadians = std::numbers::pi / 180.0;
    constexpr float viewportAspectRatio = 16.0f / 10.0f;

    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(42ULL);
    if (!verifyLongitudeSignFastContracts138(worldState)) {
        return false;
    }

    const auto eastCenterHit = engine::globe::raycastOrbitalFlatMap(
        0.5f, 0.5f, viewportAspectRatio, static_cast<float>(90.0 * degreesToRadians), 0.0f, 1.0f
    );
    const auto eastCenterGeographic = sphere::computeGeographicCoordinatesDegrees(eastCenterHit.unitDirection);
    const auto westCenterHit = engine::globe::raycastOrbitalFlatMap(
        0.5f, 0.5f, viewportAspectRatio, static_cast<float>(-90.0 * degreesToRadians), 0.0f, 1.0f
    );
    const auto westCenterGeographic = sphere::computeGeographicCoordinatesDegrees(westCenterHit.unitDirection);

    // End-to-end GPU landing + HUD & orbital inspector verification (default spawn, +90E, -90W).
    render::simulation::GpuSimulationEngine gpuSimulationEngine;
    if (!gpuSimulationEngine.initialize(graphicsDevice, worldState)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#138 GpuSimulationEngine::initialize failed)\n");
        return false;
    }

    application::ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, 640U, 360U, 1.0f)) {
        gpuSimulationEngine.shutdown();
        std::fprintf(stderr, "[test-gpu] FAILED (#138 DiagnosticHud::initialize failed)\n");
        return false;
    }

    engine::gpu::GpuSurfaceProbeResult emptyProbe{};
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
    worldState.cameraState.orbitalFlatMapEnabled = true;
    worldState.cameraState.orbitalFlatZoom = 1.0f;
    worldState.cameraState.orbitalFlatCenterLatRadians = 0.0f;

    worldState.cameraState.orbitalFlatCenterLonRadians = static_cast<float>(90.0 * degreesToRadians);
    const auto eastHoverReport = engine::world::buildFrameDiagnosticReport(
        worldState, emptyProbe, viewportAspectRatio, 0.5f, 0.5f, 60.0
    );
    diagnosticHud.updateTelemetry(eastHoverReport);
    std::string defaultAnchorHudText;
    std::string eastInspectHudText;
    const bool readDefaultAndEastHud =
        readHudElementText("anchor-coordinates", defaultAnchorHudText) &&
        readHudElementText("inspect-location", eastInspectHudText);

    engine::world::landAtPlanetDirection(worldState, eastCenterHit.unitDirection);
    gpuSimulationEngine.preparePendingSurfaceTransition(worldState);
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
    worldState.cameraState.orbitalFlatCenterLonRadians = static_cast<float>(-90.0 * degreesToRadians);
    const auto westHoverAfterEastLandReport = engine::world::buildFrameDiagnosticReport(
        worldState, emptyProbe, viewportAspectRatio, 0.5f, 0.5f, 60.0
    );
    diagnosticHud.updateTelemetry(westHoverAfterEastLandReport);
    std::string eastAnchorHudText;
    std::string westInspectHudText;
    const bool readEastLandAndWestInspectHud =
        readHudElementText("anchor-coordinates", eastAnchorHudText) &&
        readHudElementText("inspect-location", westInspectHudText);

    diagnosticHud.shutdown();
    gpuSimulationEngine.shutdown();

    char expectedEastInspectSuffix[64]{};
    char expectedWestInspectSuffix[64]{};
    std::snprintf(
        expectedEastInspectSuffix,
        sizeof(expectedEastInspectSuffix),
        ", %+.1f deg",
        eastHoverReport.inspectedPlanetCell.longitudeDegrees
    );
    std::snprintf(
        expectedWestInspectSuffix,
        sizeof(expectedWestInspectSuffix),
        ", %+.1f deg",
        westHoverAfterEastLandReport.inspectedPlanetCell.longitudeDegrees
    );

    const bool hudContractPassed =
        readDefaultAndEastHud &&
        readEastLandAndWestInspectHud &&
        eastHoverReport.hasInspectedPlanetCell &&
        eastHoverReport.inspectedPlanetCell.longitudeDegrees > 88.0 &&
        eastHoverReport.inspectedPlanetCell.longitudeDegrees < 92.0 &&
        westHoverAfterEastLandReport.hasInspectedPlanetCell &&
        westHoverAfterEastLandReport.inspectedPlanetCell.longitudeDegrees < -88.0 &&
        westHoverAfterEastLandReport.inspectedPlanetCell.longitudeDegrees > -92.0 &&
        defaultAnchorHudText.find("lat +14.00, lon -22.00") != std::string::npos &&
        eastAnchorHudText.find("lat +0.00, lon +90.00") != std::string::npos &&
        eastInspectHudText.find(expectedEastInspectSuffix) != std::string::npos &&
        westInspectHudText.find(expectedWestInspectSuffix) != std::string::npos;
    if (!hudContractPassed) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#138 HUD parity): defaultAnchor='%s' eastAnchor='%s' eastInspect='%s' westInspect='%s'\n",
            defaultAnchorHudText.c_str(),
            eastAnchorHudText.c_str(),
            eastInspectHudText.c_str(),
            westInspectHudText.c_str()
        );
        return false;
    }

    std::printf(
        "[test-gpu] #138 East-positive longitude parity (flatMap/3DGlobe/ENU/dateline/HUD/spawn): +90E=%.4f -90W=%.4f defaultAnchor='%s' eastAnchor='%s' (PASS)\n",
        eastCenterGeographic.longitudeDegrees,
        westCenterGeographic.longitudeDegrees,
        defaultAnchorHudText.c_str(),
        eastAnchorHudText.c_str()
    );
    return true;
}

} // namespace derivean::application::test
