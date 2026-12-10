#include "SimulationTestSupport.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "geography/type/GeographicCoordinatesDegrees.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "math/type/Vector3Double.hpp"
#include "planet/fn/ComputeElevationHistogram.hpp"

#include <array>
#include <cmath>

namespace derivean::simulation::test {
namespace {

void verifyGeographicLongitudeConventionAndRoundTrip(int& failureCount) {
    const math::Vector3Double primeMeridianDirection = sphere::computeDirectionFromGeographicDegrees(0.0, 0.0);
    const math::Vector3Double eastNinetyDirection = sphere::computeDirectionFromGeographicDegrees(0.0, 90.0);
    const math::Vector3Double westNinetyDirection = sphere::computeDirectionFromGeographicDegrees(0.0, -90.0);
    const math::Vector3Double positiveAntimeridianDirection = sphere::computeDirectionFromGeographicDegrees(0.0, 180.0);
    const math::Vector3Double negativeAntimeridianDirection =
        sphere::computeDirectionFromGeographicDegrees(0.0, -180.0);
    const math::Vector3Double northPoleDirection = sphere::computeDirectionFromGeographicDegrees(90.0, 0.0);
    const math::Vector3Double southPoleDirection = sphere::computeDirectionFromGeographicDegrees(-90.0, 0.0);

    const sphere::GeographicCoordinatesDegrees primeMeridianCoordinates =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{1.0, 0.0, 0.0});
    const sphere::GeographicCoordinatesDegrees eastNinetyCoordinates =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{0.0, 0.0, -1.0});
    const sphere::GeographicCoordinatesDegrees westNinetyCoordinates =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{0.0, 0.0, 1.0});
    const sphere::GeographicCoordinatesDegrees exactAntimeridianPositiveZero =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{-1.0, 0.0, 0.0});
    const sphere::GeographicCoordinatesDegrees exactAntimeridianNegativeZero =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{-1.0, 0.0, -0.0});

    const bool cardinalDirectionsValid =
        std::abs(primeMeridianDirection.coordinateX - 1.0) < 1.0e-14 &&
        std::abs(primeMeridianDirection.coordinateY) < 1.0e-14 &&
        std::abs(primeMeridianDirection.coordinateZ) < 1.0e-14 && !std::signbit(primeMeridianDirection.coordinateZ) &&
        std::abs(eastNinetyDirection.coordinateX) < 1.0e-14 && std::abs(eastNinetyDirection.coordinateY) < 1.0e-14 &&
        std::abs(eastNinetyDirection.coordinateZ + 1.0) < 1.0e-14 &&
        std::abs(westNinetyDirection.coordinateX) < 1.0e-14 && std::abs(westNinetyDirection.coordinateY) < 1.0e-14 &&
        std::abs(westNinetyDirection.coordinateZ - 1.0) < 1.0e-14 &&
        std::abs(positiveAntimeridianDirection.coordinateX + 1.0) < 1.0e-14 &&
        std::abs(negativeAntimeridianDirection.coordinateX + 1.0) < 1.0e-14 &&
        std::abs(northPoleDirection.coordinateY - 1.0) < 1.0e-14 &&
        std::abs(southPoleDirection.coordinateY + 1.0) < 1.0e-14 &&
        std::abs(primeMeridianCoordinates.longitudeDegrees) < 1.0e-14 &&
        !std::signbit(primeMeridianCoordinates.longitudeDegrees) &&
        std::abs(eastNinetyCoordinates.longitudeDegrees - 90.0) < 1.0e-12 &&
        std::abs(westNinetyCoordinates.longitudeDegrees + 90.0) < 1.0e-12 &&
        std::abs(exactAntimeridianPositiveZero.longitudeDegrees - 180.0) < 1.0e-12 &&
        std::abs(exactAntimeridianNegativeZero.longitudeDegrees - 180.0) < 1.0e-12;
    requireSimulationCondition(
        failureCount, cardinalDirectionsValid,
        "#138: Geographic conversion uses East-positive longitude (-Z is +90E, +Z is -90W, -X is +/-180, no -0.0)");

    const math::Vector3Double eastAcrossDatelineDirection = sphere::computeDirectionFromGeographicDegrees(15.0, 180.5);
    const math::Vector3Double westEquivalentDirection = sphere::computeDirectionFromGeographicDegrees(15.0, -179.5);
    const math::Vector3Double westAcrossDatelineDirection =
        sphere::computeDirectionFromGeographicDegrees(-25.0, -180.5);
    const math::Vector3Double eastEquivalentDirection = sphere::computeDirectionFromGeographicDegrees(-25.0, 179.5);
    const sphere::GeographicCoordinatesDegrees eastAcrossDatelineCoordinates =
        sphere::computeGeographicCoordinatesDegrees(eastAcrossDatelineDirection);
    const sphere::GeographicCoordinatesDegrees westAcrossDatelineCoordinates =
        sphere::computeGeographicCoordinatesDegrees(westAcrossDatelineDirection);

    const bool antimeridianCrossingValid =
        math::computeDotProduct(eastAcrossDatelineDirection, westEquivalentDirection) > 1.0 - 1.0e-14 &&
        math::computeDotProduct(westAcrossDatelineDirection, eastEquivalentDirection) > 1.0 - 1.0e-14 &&
        std::abs(eastAcrossDatelineCoordinates.latitudeDegrees - 15.0) < 1.0e-12 &&
        std::abs(eastAcrossDatelineCoordinates.longitudeDegrees + 179.5) < 1.0e-12 &&
        std::abs(westAcrossDatelineCoordinates.latitudeDegrees + 25.0) < 1.0e-12 &&
        std::abs(westAcrossDatelineCoordinates.longitudeDegrees - 179.5) < 1.0e-12;
    requireSimulationCondition(
        failureCount, antimeridianCrossingValid,
        "#138: Antimeridian/dateline crossing wraps +180.5 -> -179.5 and -180.5 -> +179.5 continuously");

    constexpr double testLatitudesDegrees[] = {-75.0, -45.0, -14.0, 0.0, 14.0, 45.0, 75.0};
    constexpr double testLongitudesDegrees[] = {-179.9, -150.0, -90.0, -22.0, -0.1, 0.0, 0.1, 22.0, 90.0, 150.0, 179.9};
    const math::Vector3Double northPoleAxis{0.0, 1.0, 0.0};
    bool roundTripAndEastTangentValid = true;
    for (const double latitudeDegrees : testLatitudesDegrees) {
        for (const double longitudeDegrees : testLongitudesDegrees) {
            const math::Vector3Double direction =
                sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees);
            const double lengthError = std::abs(math::computeVectorLength(direction) - 1.0);
            const sphere::GeographicCoordinatesDegrees recovered =
                sphere::computeGeographicCoordinatesDegrees(direction);
            const math::Vector3Double reconstructed =
                sphere::computeDirectionFromGeographicDegrees(recovered.latitudeDegrees, recovered.longitudeDegrees);
            const math::Vector3Double eastwardStepDirection =
                sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees + 1.0e-4);
            const math::Vector3Double finiteDifferenceEast =
                math::normalizeVector(math::subtractVectors(eastwardStepDirection, direction));
            const math::Vector3Double localEastTangent =
                math::normalizeVector(math::computeCrossProduct(northPoleAxis, direction));

            if (lengthError > 1.0e-14 || std::abs(recovered.latitudeDegrees - latitudeDegrees) > 1.0e-11 ||
                std::abs(recovered.longitudeDegrees - longitudeDegrees) > 1.0e-11 ||
                math::computeDotProduct(direction, reconstructed) < 1.0 - 1.0e-14 ||
                math::computeDotProduct(finiteDifferenceEast, localEastTangent) < 0.999999) {
                roundTripAndEastTangentValid = false;
            }
        }
    }
    requireSimulationCondition(failureCount, roundTripAndEastTangentValid,
                               "#138: Geographic <-> unit-vector round-trip (<1e-11 deg) and local ENU east tangent "
                               "agreement hold across S^2");
}

void verifyElevationHistogramInvariants(int& failureCount) {
    const std::array<double, 4> bimodalElevations = {-2000.0, -2000.0, 4000.0, 4000.0};
    const std::array<double, 4> bimodalAreas = {35.0, 35.0, 15.0, 15.0};
    const planet::ElevationHistogram bimodalHistogram =
        planet::computeAreaWeightedElevationHistogram(bimodalElevations, bimodalAreas);
    const double expectedMeanElevation = 0.70 * (-2000.0) + 0.30 * 4000.0;
    double manualBinSum = 0.0;
    for (double fraction : bimodalHistogram.binAreaFractions) {
        manualBinSum += fraction;
    }

    const std::array<double, 3> flatElevations = {125.0, 125.0, 125.0};
    const std::array<double, 3> flatAreas = {10.0, 20.0, 30.0};
    const planet::ElevationHistogram flatHistogram =
        planet::computeAreaWeightedElevationHistogram(flatElevations, flatAreas);

    requireSimulationCondition(
        failureCount,
        std::abs(bimodalHistogram.totalSurfaceAreaFraction - 1.0) < 1.0e-12 && std::abs(manualBinSum - 1.0) < 1.0e-12 &&
            std::abs(bimodalHistogram.minimumElevationMeters - (-2000.0)) < 1.0e-12 &&
            std::abs(bimodalHistogram.maximumElevationMeters - 4000.0) < 1.0e-12 &&
            std::abs(bimodalHistogram.meanElevationMeters - expectedMeanElevation) < 1.0e-12 &&
            std::abs(bimodalHistogram.percentile10ElevationMeters - (-2000.0)) < 1.0e-12 &&
            std::abs(bimodalHistogram.percentile50ElevationMeters - (-2000.0)) < 1.0e-12 &&
            std::abs(bimodalHistogram.percentile90ElevationMeters - 4000.0) < 1.0e-12 &&
            std::abs(bimodalHistogram.binAreaFractions[0] - 0.70) < 1.0e-12 &&
            std::abs(bimodalHistogram.binAreaFractions[planet::kElevationHistogramBinCount - 1U] - 0.30) < 1.0e-12 &&
            std::abs(flatHistogram.totalSurfaceAreaFraction - 1.0) < 1.0e-12 &&
            std::abs(flatHistogram.meanElevationMeters - 125.0) < 1.0e-12,
        "#97: Area-weighted elevation histogram conserves 100% area fraction and matches exact bimodal/flat quantiles");
}

} // namespace

int runGeographicCoordinatesTests() {
    int failureCount = 0;
    verifyGeographicLongitudeConventionAndRoundTrip(failureCount);
    verifyElevationHistogramInvariants(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
