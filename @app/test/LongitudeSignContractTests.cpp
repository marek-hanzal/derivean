#include "LongitudeSignContractTests.hpp"

#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "math/type/Vector3Double.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test {

namespace {

double wrapSignedAngleDifferenceDegrees(double firstDegrees, double secondDegrees) noexcept {
    return std::remainder(firstDegrees - secondDegrees, 360.0);
}

} // namespace

bool verifyLongitudeSignFastContracts138() {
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

    return true;
}

} // namespace derivean::application::test
