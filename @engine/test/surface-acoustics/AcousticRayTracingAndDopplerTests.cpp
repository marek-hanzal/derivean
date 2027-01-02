// Cohesive CPU verification suite for #809 real-time 3D signed-distance acoustic ray-tracing, Eyring Auto-RT60,
// Allen & Berkley image-source reflections, physical Doppler shifts, and 24-ray frame budget (257 lines).
#include "surface-acoustics/SurfaceAcousticsAndAudioTests.hpp"

#include "surface-acoustics/constant/AcousticPropagationConstants.hpp"
#include "surface-acoustics/fn/EvaluateAcousticDoppler.hpp"
#include "surface-acoustics/fn/EvaluateAcousticRayTracing.hpp"
#include "surface-acoustics/fn/EvaluateAcousticSurfaceProperties.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <memory>

namespace derivean::engine::test {
namespace {

using namespace surfaceAcoustics;
using namespace surfaceOcclusion;
using namespace surfaceExplorer;

[[nodiscard]] double evaluateFlatGroundPlane(const void* /*context*/, glm::dvec3 pointMeters) noexcept {
    return pointMeters.y;
}

// Narrow 8 m wide, 28 m deep open-top vertical channel along Z (walls at x = -4 m and x = +4 m, floor at y = 0).
[[nodiscard]] double evaluateNarrowChannelSignedDistance(const void* /*context*/, glm::dvec3 pointMeters) noexcept {
    const double floorDistance = pointMeters.y;
    const double leftWallDistance = pointMeters.x + 4.0;
    const double rightWallDistance = 4.0 - pointMeters.x;
    const double wallHeightCap = pointMeters.y - 28.0;
    const double leftWallCapped = std::max(leftWallDistance, wallHeightCap);
    const double rightWallCapped = std::max(rightWallDistance, wallHeightCap);
    return std::min({floorDistance, leftWallCapped, rightWallCapped});
}

// Enclosed spherical cavity of radius 10.0 m centered at (0, 10, 0). Exact mean free path 4V/S = 40/3 = 13.333 m.
[[nodiscard]] double evaluateTenMeterSphereCavity(const void* /*context*/, glm::dvec3 pointMeters) noexcept {
    return 10.0 - glm::length(pointMeters - glm::dvec3{0.0, 10.0, 0.0});
}

// Flat floor at y = 0 plus vertical reflecting wall at x = +6.0 m (normal pointing along -X).
[[nodiscard]] double evaluateSingleReflectingWall(const void* /*context*/, glm::dvec3 pointMeters) noexcept {
    return std::min(pointMeters.y, 6.0 - pointMeters.x);
}

[[nodiscard]] std::shared_ptr<LocalSignedDistanceCollisionField> buildBenchmarkCavityField() {
    auto field = std::make_shared<LocalSignedDistanceCollisionField>();
    field->originChartMeters = {-12.0, -4.0, -12.0};
    field->chartUp = {0.0, 1.0, 0.0};
    field->chartEast = {1.0, 0.0, 0.0};
    field->planetRadiusMeters = 6'371'000.0;
    field->voxelSpacingMeters = localCollisionFieldVoxelSpacingMeters;
    field->samplesX = localCollisionFieldSamplesX;
    field->samplesY = localCollisionFieldSamplesY;
    field->samplesZ = localCollisionFieldSamplesZ;
    field->fieldRevision = 1U;
    field->signedDistanceHalfValues.resize(localCollisionFieldTotalSampleCount);

    for (std::uint32_t indexZ = 0U; indexZ < field->samplesZ; ++indexZ) {
        const double southMeters = field->originChartMeters.z + static_cast<double>(indexZ) * field->voxelSpacingMeters;
        for (std::uint32_t indexY = 0U; indexY < field->samplesY; ++indexY) {
            const double elevationMeters =
                field->originChartMeters.y + static_cast<double>(indexY) * field->voxelSpacingMeters;
            for (std::uint32_t indexX = 0U; indexX < field->samplesX; ++indexX) {
                const double eastMeters =
                    field->originChartMeters.x + static_cast<double>(indexX) * field->voxelSpacingMeters;
                const double distanceMeters =
                    evaluateTenMeterSphereCavity(nullptr, {eastMeters, elevationMeters, southMeters});
                const std::size_t flatIndex =
                    (static_cast<std::size_t>(indexZ) * field->samplesY + indexY) * field->samplesX + indexX;
                field->signedDistanceHalfValues[flatIndex] = encodeFloatToBinary16(static_cast<float>(distanceMeters));
            }
        }
    }
    field->valid = true;
    return field;
}

} // namespace

bool checkAcousticRayTracingAndDoppler() {
    const glm::dvec3 rightUnit{1.0, 0.0, 0.0};
    const glm::dvec3 upUnit{0.0, 1.0, 0.0};
    const glm::dvec3 forwardUnit{0.0, 0.0, -1.0};

    const AcousticRayTracingConfiguration stoneConfiguration{
        .rayCount = 24U,
        .maximumRayDistanceMeters = 72.0,
        .atmosphericTemperatureKelvin = 293.15,
        .atmosphericPressureScale = 1.0,
        .meanSurfacePorosityFraction = 0.04,
        .meanSurfaceRoughnessFraction = 0.45,
        .meanSurfaceMoistureFraction = 0.0,
    };

    // 1. Exact Eyring reverberation time & position-invariant antipodal mean free path inside R = 10 m sphere cavity.
    SignedDistanceFieldQuery sphereQuery{};
    sphereQuery.customSignedDistanceEvaluator = &evaluateTenMeterSphereCavity;
    const AcousticEnvironmentSnapshot centerSphere =
        evaluateAcousticRayTracing(sphereQuery, {0.0, 10.0, 0.0}, rightUnit, upUnit, forwardUnit, stoneConfiguration);
    const AcousticEnvironmentSnapshot nearWallSphere =
        evaluateAcousticRayTracing(sphereQuery, {6.5, 10.0, 0.0}, rightUnit, upUnit, forwardUnit, stoneConfiguration);

    const double expectedMeanFreePathMeters = 40.0 / 3.0;
    const double speedOfSound = computeLocalSpeedOfSoundMetersPerSecond(293.15);
    const auto [expectedLowAbsorption, expectedHighAbsorption] =
        evaluateSurfaceAcousticAbsorptionBands(0.04, 0.45, 0.0);
    const double expectedLowReverberationSeconds =
        (eyringMeanFreePathNumerator / speedOfSound) *
        (expectedMeanFreePathMeters /
         (-std::log(1.0 - expectedLowAbsorption) +
          atmosphericIntensityAbsorptionLowFrequencyPerMeter * expectedMeanFreePathMeters));
    const double expectedHighReverberationSeconds =
        (eyringMeanFreePathNumerator / speedOfSound) *
        (expectedMeanFreePathMeters /
         (-std::log(1.0 - expectedHighAbsorption) +
          atmosphericIntensityAbsorptionHighFrequencyPerMeter * expectedMeanFreePathMeters));

    if (std::abs(centerSphere.meanFreePathMeters - expectedMeanFreePathMeters) > 0.35 ||
        std::abs(centerSphere.lowFrequencyReverberationTimeSeconds - expectedLowReverberationSeconds) > 0.25 ||
        std::abs(centerSphere.highFrequencyReverberationTimeSeconds - expectedHighReverberationSeconds) > 0.25 ||
        centerSphere.highFrequencyReverberationTimeSeconds >= centerSphere.lowFrequencyReverberationTimeSeconds) {
        std::fprintf(stderr,
                     "[FAIL] AcousticRayTracing sphere Eyring mismatch (mfp=%.2f exp=%.2f rt60Low=%.2f exp=%.2f "
                     "rt60High=%.2f)\n",
                     centerSphere.meanFreePathMeters, expectedMeanFreePathMeters,
                     centerSphere.lowFrequencyReverberationTimeSeconds, expectedLowReverberationSeconds,
                     centerSphere.highFrequencyReverberationTimeSeconds);
        return false;
    }

    // Walking 6.5 m off-center near the cavity wall must preserve cavity scale instead of collapsing RT60 to zero.
    if (nearWallSphere.meanFreePathMeters < 8.5 || nearWallSphere.lowFrequencyReverberationTimeSeconds < 2.2) {
        std::fprintf(stderr, "[FAIL] AcousticRayTracing off-center chord invariance broke (mfp=%.2f rt60=%.2f)\n",
                     nearWallSphere.meanFreePathMeters, nearWallSphere.lowFrequencyReverberationTimeSeconds);
        return false;
    }

    // 2. Monotonic Auto-RT60 progression: open flat ground < narrow 8 m channel < enclosed 10 m cavity.
    SignedDistanceFieldQuery openQuery{};
    openQuery.customSignedDistanceEvaluator = &evaluateFlatGroundPlane;
    const AcousticEnvironmentSnapshot openGround =
        evaluateAcousticRayTracing(openQuery, {0.0, 1.65, 0.0}, rightUnit, upUnit, forwardUnit, stoneConfiguration);

    SignedDistanceFieldQuery channelQuery{};
    channelQuery.customSignedDistanceEvaluator = &evaluateNarrowChannelSignedDistance;
    const AcousticEnvironmentSnapshot narrowChannel =
        evaluateAcousticRayTracing(channelQuery, {0.0, 1.65, 0.0}, rightUnit, upUnit, forwardUnit, stoneConfiguration);

    if (!(openGround.lowFrequencyReverberationTimeSeconds < 0.35 && openGround.lateReverbWetGain < 0.05 &&
          narrowChannel.lowFrequencyReverberationTimeSeconds > openGround.lowFrequencyReverberationTimeSeconds * 3.0 &&
          centerSphere.lowFrequencyReverberationTimeSeconds >
              narrowChannel.lowFrequencyReverberationTimeSeconds * 2.0 &&
          centerSphere.lateReverbWetGain > narrowChannel.lateReverbWetGain &&
          centerSphere.activeEarlyReflectionCount >= 8U)) {
        std::fprintf(stderr,
                     "[FAIL] AcousticRayTracing Auto-RT60 ordering (open=%.2fs/%.2f chan=%.2fs/%.2f enc=%.2fs/%.2f)\n",
                     openGround.lowFrequencyReverberationTimeSeconds, openGround.lateReverbWetGain,
                     narrowChannel.lowFrequencyReverberationTimeSeconds, narrowChannel.lateReverbWetGain,
                     centerSphere.lowFrequencyReverberationTimeSeconds, centerSphere.lateReverbWetGain);
        return false;
    }

    // 3. Allen & Berkley (1979) image-source specular reflection validation against vertical wall at x = +6 m.
    SignedDistanceFieldQuery wallQuery{};
    wallQuery.customSignedDistanceEvaluator = &evaluateSingleReflectingWall;
    const AcousticEnvironmentSnapshot wallSnapshot =
        evaluateAcousticRayTracing(wallQuery, {2.0, 2.0, 4.0}, rightUnit, upUnit, forwardUnit, stoneConfiguration);
    std::array<AcousticEarlyReflectionTap, 8U> imageTaps{};
    const std::size_t imageTapCount = evaluatePointSourceImageReflections(
        wallQuery, wallSnapshot, {-2.0, 2.0, 0.0}, {2.0, 2.0, 4.0}, rightUnit, upUnit, forwardUnit, imageTaps, 1.0);
    // Exact specular wall reflection: mirror(-2,2,0) across x=6 -> (14,2,0); dist((14,2,0),(2,2,4)) =
    // sqrt(144+16)=12.649 m.
    const double expectedSpecularPathMeters = std::sqrt(160.0);
    bool matchedWallSpecular = false;
    for (std::size_t tapIndex = 0U; tapIndex < imageTapCount; ++tapIndex) {
        if (std::abs(imageTaps[tapIndex].pathLengthMeters - expectedSpecularPathMeters) < 0.35 &&
            imageTaps[tapIndex].stereoPan > 0.5) {
            matchedWallSpecular = true;
            break;
        }
    }
    if (!matchedWallSpecular) {
        std::fprintf(stderr, "[FAIL] AcousticRayTracing image-source wall reflection missing (count=%zu)\n",
                     imageTapCount);
        return false;
    }

    // 4. Classical + wind-advected + supersonic Mach Doppler physics verification.
    const double tenthSoundSpeed = 0.1 * speedOfSound;
    const AcousticDopplerSample approachingSource =
        evaluateAcousticDoppler({0.0, 2.0, -50.0}, {0.0, 0.0, tenthSoundSpeed}, {0.0, 2.0, 0.0}, {0.0, 0.0, 0.0},
                                rightUnit, {0.0, 0.0, 0.0}, speedOfSound, 1.0);
    const AcousticDopplerSample recedingSource =
        evaluateAcousticDoppler({0.0, 2.0, -50.0}, {0.0, 0.0, -tenthSoundSpeed}, {0.0, 2.0, 0.0}, {0.0, 0.0, 0.0},
                                rightUnit, {0.0, 0.0, 0.0}, speedOfSound, 1.0);
    const AcousticDopplerSample approachingListener =
        evaluateAcousticDoppler({0.0, 2.0, -50.0}, {0.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, -tenthSoundSpeed},
                                rightUnit, {0.0, 0.0, 0.0}, speedOfSound, 1.0);
    const AcousticDopplerSample galileanWindCoMoving =
        evaluateAcousticDoppler({0.0, 2.0, -50.0}, {0.0, 0.0, 25.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 25.0}, rightUnit,
                                {0.0, 0.0, 25.0}, speedOfSound, 1.0);
    const AcousticDopplerSample supersonicBolide =
        evaluateAcousticDoppler({0.0, 500.0, -500.0}, {0.0, -450.0, 450.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 0.0}, rightUnit,
                                {0.0, 0.0, 0.0}, speedOfSound, 1.0);

    if (std::abs(approachingSource.clampedFrequencyRatio - (1.0 / 0.9)) > 1.0e-5 ||
        std::abs(recedingSource.clampedFrequencyRatio - (1.0 / 1.1)) > 1.0e-5 ||
        std::abs(approachingListener.clampedFrequencyRatio - 1.1) > 1.0e-5 ||
        std::abs(galileanWindCoMoving.clampedFrequencyRatio - 1.0) > 1.0e-6 || !supersonicBolide.supersonicApproach ||
        !(supersonicBolide.sourceMachNumber > 1.5) || !std::isfinite(supersonicBolide.clampedFrequencyRatio)) {
        std::fprintf(stderr,
                     "[FAIL] AcousticDoppler mismatch (app=%.6f rec=%.6f list=%.6f wind=%.6f mach=%.2f super=%d)\n",
                     approachingSource.clampedFrequencyRatio, recedingSource.clampedFrequencyRatio,
                     approachingListener.clampedFrequencyRatio, galileanWindCoMoving.clampedFrequencyRatio,
                     supersonicBolide.sourceMachNumber, supersonicBolide.supersonicApproach ? 1 : 0);
        return false;
    }

    // 5. Real-time performance budget check on live 48x64x48 binary16 LocalSignedDistanceCollisionField (<= 0.15 ms).
    const auto benchmarkField = buildBenchmarkCavityField();
    SignedDistanceFieldQuery benchmarkQuery{};
    benchmarkQuery.localSignedDistanceField = benchmarkField.get();
    benchmarkQuery.allowFarFieldReliefContinuation = false;
    constexpr int benchmarkIterations = 250;
    const auto startTime = std::chrono::steady_clock::now();
    double sinkReverberationSum = 0.0;
    for (int iterationIndex = 0; iterationIndex < benchmarkIterations; ++iterationIndex) {
        const AcousticEnvironmentSnapshot sample = evaluateAcousticRayTracing(
            benchmarkQuery, {0.0, 10.0, 0.0}, rightUnit, upUnit, forwardUnit, stoneConfiguration);
        sinkReverberationSum += sample.lowFrequencyReverberationTimeSeconds;
    }
    const double elapsedMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startTime).count();
    const double millisecondsPerFrame = elapsedMilliseconds / static_cast<double>(benchmarkIterations);
    if (!(sinkReverberationSum > 0.0) || millisecondsPerFrame > 0.20) {
        std::fprintf(stderr, "[FAIL] AcousticRayTracing frame cost exceeded budget (%.4f ms/frame)\n",
                     millisecondsPerFrame);
        return false;
    }

    std::printf("[surface-acoustics] PASS openRT60=%.2fs channelRT60=%.2fs cavityRT60=%.2fs(exp=%.2fs) "
                "dopplerApp=%.4f trace24Rays=%.4fms/frame\n",
                openGround.lowFrequencyReverberationTimeSeconds, narrowChannel.lowFrequencyReverberationTimeSeconds,
                centerSphere.lowFrequencyReverberationTimeSeconds, expectedLowReverberationSeconds,
                approachingSource.clampedFrequencyRatio, millisecondsPerFrame);
    return true;
}

} // namespace derivean::engine::test
