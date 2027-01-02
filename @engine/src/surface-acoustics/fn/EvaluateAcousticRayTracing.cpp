// Cohesive real-time 3D signed-distance acoustic propagation solver (#809): antipodal Fibonacci-sphere Auto-RT60
// enclosure probing, Allen & Berkley (1979) first-order image-source reflections, and temporal environment smoothing
// (385 lines; shares orthonormal listener framing, surface reflectivity, and atmospheric absorption helpers).
#include "surface-acoustics/fn/EvaluateAcousticRayTracing.hpp"

#include "surface-acoustics/constant/AcousticPropagationConstants.hpp"
#include "surface-acoustics/fn/EvaluateAcousticSurfaceProperties.hpp"
#include "surface-occlusion/fn/TraceSignedDistanceRay.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceAcoustics {
namespace {

constexpr double goldenAngleRadians = std::numbers::pi * (3.0 - 2.2360679774997896964);
constexpr double goldenRatioAzimuthStepRadians = 2.0 * std::numbers::pi * 0.6180339887498948482;

struct OrthonormalListenerFrame {
    glm::dvec3 rightUnit{1.0, 0.0, 0.0};
    glm::dvec3 upUnit{0.0, 1.0, 0.0};
    glm::dvec3 forwardUnit{0.0, 0.0, -1.0};
};

[[nodiscard]] glm::dvec3 normalizeSafe(glm::dvec3 vector, glm::dvec3 fallback) noexcept {
    const double length = glm::length(vector);
    return (std::isfinite(length) && length > 1.0e-9) ? (vector / length) : fallback;
}

[[nodiscard]] OrthonormalListenerFrame buildListenerFrame(glm::dvec3 rightInput, glm::dvec3 upInput,
                                                          glm::dvec3 forwardInput) noexcept {
    const glm::dvec3 forwardUnit = normalizeSafe(forwardInput, {0.0, 0.0, -1.0});
    const glm::dvec3 rightUnit = normalizeSafe(rightInput, {1.0, 0.0, 0.0});
    const glm::dvec3 upUnit = normalizeSafe(upInput, {0.0, 1.0, 0.0});
    return {rightUnit, upUnit, forwardUnit};
}

[[nodiscard]] glm::dvec3 projectIntoListenerFrame(const OrthonormalListenerFrame& frame,
                                                  glm::dvec3 directionChartUnit) noexcept {
    return normalizeSafe({glm::dot(directionChartUnit, frame.rightUnit), glm::dot(directionChartUnit, frame.upUnit),
                          glm::dot(directionChartUnit, frame.forwardUnit)},
                         {0.0, 0.0, 1.0});
}

[[nodiscard]] double computeEyringReverberationTimeSeconds(double meanFreePathMeters,
                                                           double effectiveAreaAbsorptionFraction,
                                                           double airIntensityAbsorptionPerMeter,
                                                           double speedOfSoundMetersPerSecond) noexcept {
    if (!(meanFreePathMeters > 0.05)) {
        return minimumAcousticReverberationTimeSeconds;
    }
    const double clampedAbsorption = std::clamp(effectiveAreaAbsorptionFraction, 0.015, 0.999);
    const double boundaryLossTerm = -std::log(1.0 - clampedAbsorption);
    const double atmosphericLossTerm = std::max(airIntensityAbsorptionPerMeter, 0.0) * meanFreePathMeters;
    const double totalLossPerFreePath = std::max(boundaryLossTerm + atmosphericLossTerm, 1.0e-4);
    const double rawTimeSeconds =
        (eyringMeanFreePathNumerator / speedOfSoundMetersPerSecond) * (meanFreePathMeters / totalLossPerFreePath);
    return std::clamp(rawTimeSeconds, minimumAcousticReverberationTimeSeconds, maximumAcousticReverberationTimeSeconds);
}

[[nodiscard]] double smoothStepRange(double edgeLow, double edgeHigh, double value) noexcept {
    if (edgeHigh <= edgeLow) {
        return value >= edgeHigh ? 1.0 : 0.0;
    }
    const double fraction = std::clamp((value - edgeLow) / (edgeHigh - edgeLow), 0.0, 1.0);
    return fraction * fraction * (3.0 - 2.0 * fraction);
}

} // namespace

AcousticEnvironmentSnapshot evaluateAcousticRayTracing(const surfaceOcclusion::SignedDistanceFieldQuery& query,
                                                       glm::dvec3 listenerPositionChartMeters,
                                                       glm::dvec3 listenerRightChartUnit,
                                                       glm::dvec3 listenerUpChartUnit,
                                                       glm::dvec3 listenerForwardChartUnit,
                                                       const AcousticRayTracingConfiguration& configuration) noexcept {
    AcousticEnvironmentSnapshot snapshot{};
    const double speedOfSoundMetersPerSecond =
        computeLocalSpeedOfSoundMetersPerSecond(configuration.atmosphericTemperatureKelvin);
    const double atmosphericTransmission =
        computeAtmosphericAcousticTransmissionGain(configuration.atmosphericPressureScale);
    const auto [surfaceLowAbsorption, surfaceHighAbsorption] = evaluateSurfaceAcousticAbsorptionBands(
        configuration.meanSurfacePorosityFraction, configuration.meanSurfaceRoughnessFraction,
        configuration.meanSurfaceMoistureFraction);

    snapshot.speedOfSoundMetersPerSecond = speedOfSoundMetersPerSecond;
    snapshot.atmosphericAcousticTransmissionGain = atmosphericTransmission;
    snapshot.meanSurfaceLowFrequencyAbsorptionFraction = surfaceLowAbsorption;
    snapshot.meanSurfaceHighFrequencyAbsorptionFraction = surfaceHighAbsorption;

    const std::uint32_t clampedRayCount =
        std::clamp(configuration.rayCount, minimumAcousticRayCount, maximumAcousticRayCount);
    const std::uint32_t pairCount = std::max(clampedRayCount / 2U, 8U);
    const std::uint32_t totalRayCount = pairCount * 2U;
    snapshot.tracedRayCount = totalRayCount;

    const double maximumRayDistanceMeters =
        (std::isfinite(configuration.maximumRayDistanceMeters) && configuration.maximumRayDistanceMeters > 2.0)
            ? configuration.maximumRayDistanceMeters
            : defaultAcousticRayMaximumDistanceMeters;
    snapshot.minimumWallDistanceMeters = maximumRayDistanceMeters;

    const OrthonormalListenerFrame listenerFrame =
        buildListenerFrame(listenerRightChartUnit, listenerUpChartUnit, listenerForwardChartUnit);
    const double azimuthOffsetRadians =
        configuration.enableTemporalAzimuthRotation
            ? std::fmod(static_cast<double>(configuration.frameIndex) * goldenRatioAzimuthStepRadians,
                        2.0 * std::numbers::pi)
            : 0.0;
    const double lowAirAbsorptionPerMeter = computeAtmosphericIntensityAbsorptionPerMeter(
        atmosphericIntensityAbsorptionLowFrequencyPerMeter, configuration.atmosphericPressureScale);
    const double highAirAbsorptionPerMeter = computeAtmosphericIntensityAbsorptionPerMeter(
        atmosphericIntensityAbsorptionHighFrequencyPerMeter, configuration.atmosphericPressureScale);

    std::array<AcousticEarlyReflectionTap, maximumAcousticRayCount> candidateTaps{};
    std::size_t candidateTapCount = 0U;

    std::uint32_t hitRayCount = 0U;
    std::uint32_t upperHemisphereHitCount = 0U;
    std::uint32_t opposingChordCount = 0U;
    double opposingChordSumMeters = 0.0;
    double singleHitDistanceSumMeters = 0.0;
    double minimumWallDistanceMeters = maximumRayDistanceMeters;

    for (std::uint32_t pairIndex = 0U; pairIndex < pairCount; ++pairIndex) {
        const double elevationCosine = (static_cast<double>(pairIndex) + 0.5) / static_cast<double>(pairCount);
        const double horizontalRadius = std::sqrt(std::max(0.0, 1.0 - elevationCosine * elevationCosine));
        const double azimuthRadians = static_cast<double>(pairIndex) * goldenAngleRadians + azimuthOffsetRadians;
        const glm::dvec3 upperDirectionUnit{
            horizontalRadius * std::cos(azimuthRadians),
            elevationCosine,
            horizontalRadius * std::sin(azimuthRadians),
        };
        const std::array<glm::dvec3, 2U> antipodalDirections{upperDirectionUnit, -upperDirectionUnit};
        std::array<surfaceOcclusion::SignedDistanceRayHit, 2U> pairHits{};

        for (std::size_t branchIndex = 0U; branchIndex < 2U; ++branchIndex) {
            const glm::dvec3 rayDirectionUnit = antipodalDirections[branchIndex];
            const surfaceOcclusion::SignedDistanceRayHit hit = surfaceOcclusion::traceSignedDistanceRay(
                query, listenerPositionChartMeters, rayDirectionUnit, maximumRayDistanceMeters);
            pairHits[branchIndex] = hit;
            if (!hit.hit) {
                continue;
            }
            ++hitRayCount;
            if (branchIndex == 0U) {
                ++upperHemisphereHitCount;
            }
            singleHitDistanceSumMeters += hit.distanceMeters;
            minimumWallDistanceMeters = std::min(minimumWallDistanceMeters, hit.distanceMeters);

            if (hit.distanceMeters >= minimumEarlyReflectionDistanceMeters &&
                candidateTapCount < candidateTaps.size()) {
                const double pathLengthMeters = 2.0 * hit.distanceMeters;
                const double normalAlignment =
                    std::clamp(glm::dot(hit.hitNormalChartUnit, -rayDirectionUnit), 0.15, 1.0);
                const double geometricAttenuation = normalAlignment / (1.0 + 0.28 * pathLengthMeters);
                const double lowReflectivity = std::sqrt(std::max(1.0 - surfaceLowAbsorption, 0.0));
                const double highReflectivity = std::sqrt(std::max(1.0 - surfaceHighAbsorption, 0.0));
                const double lowGain = atmosphericTransmission * geometricAttenuation * lowReflectivity *
                                       computeAirAmplitudeTransmission(pathLengthMeters, lowAirAbsorptionPerMeter);
                const double highGain = atmosphericTransmission * geometricAttenuation * highReflectivity *
                                        computeAirAmplitudeTransmission(pathLengthMeters, highAirAbsorptionPerMeter);
                const glm::dvec3 arrivalListenerUnit = projectIntoListenerFrame(listenerFrame, rayDirectionUnit);
                candidateTaps[candidateTapCount++] = AcousticEarlyReflectionTap{
                    .reflectionPointChartMeters = hit.hitPositionChartMeters,
                    .reflectionNormalChartUnit = hit.hitNormalChartUnit,
                    .arrivalDirectionListenerUnit = arrivalListenerUnit,
                    .pathLengthMeters = pathLengthMeters,
                    .delaySeconds = pathLengthMeters / speedOfSoundMetersPerSecond,
                    .lowFrequencyGain = lowGain,
                    .highFrequencyGain = highGain,
                    .stereoPan = std::clamp(arrivalListenerUnit.x, -1.0, 1.0),
                    .valid = true,
                };
            }
        }

        if (pairHits[0U].hit && pairHits[1U].hit) {
            ++opposingChordCount;
            opposingChordSumMeters += pairHits[0U].distanceMeters + pairHits[1U].distanceMeters;
        }
    }

    snapshot.hitRayCount = hitRayCount;
    snapshot.enclosureFraction = static_cast<double>(hitRayCount) / static_cast<double>(totalRayCount);
    snapshot.skyEscapeFraction = 1.0 - snapshot.enclosureFraction;
    snapshot.upperHemisphereEnclosureFraction =
        static_cast<double>(upperHemisphereHitCount) / static_cast<double>(pairCount);
    snapshot.opposingWallChordFraction = static_cast<double>(opposingChordCount) / static_cast<double>(pairCount);
    snapshot.minimumWallDistanceMeters = minimumWallDistanceMeters;

    // Antipodal chord mean * (2/3) matches exact mean free path 4V/S = (4/3)R for a sphere regardless of listener
    // offset from the wall, falling back smoothly to radial mean * (4/3) for semi-open canyons and ledges.
    if (opposingChordCount > 0U) {
        snapshot.meanFreePathMeters = (2.0 / 3.0) * (opposingChordSumMeters / static_cast<double>(opposingChordCount));
    } else if (hitRayCount > 0U) {
        snapshot.meanFreePathMeters = (4.0 / 3.0) * (singleHitDistanceSumMeters / static_cast<double>(hitRayCount));
    } else {
        snapshot.meanFreePathMeters = 0.0;
    }

    // Open sky acts as a unit-absorption (alpha = 1.0) boundary so exterior flat ground naturally yields near-zero
    // tail.
    snapshot.effectiveAreaLowFrequencyAbsorptionFraction =
        snapshot.skyEscapeFraction + snapshot.enclosureFraction * surfaceLowAbsorption;
    snapshot.effectiveAreaHighFrequencyAbsorptionFraction =
        snapshot.skyEscapeFraction + snapshot.enclosureFraction * surfaceHighAbsorption;

    snapshot.lowFrequencyReverberationTimeSeconds = computeEyringReverberationTimeSeconds(
        snapshot.meanFreePathMeters, snapshot.effectiveAreaLowFrequencyAbsorptionFraction, lowAirAbsorptionPerMeter,
        speedOfSoundMetersPerSecond);
    snapshot.highFrequencyReverberationTimeSeconds =
        std::min(snapshot.lowFrequencyReverberationTimeSeconds,
                 computeEyringReverberationTimeSeconds(snapshot.meanFreePathMeters,
                                                       snapshot.effectiveAreaHighFrequencyAbsorptionFraction,
                                                       highAirAbsorptionPerMeter, speedOfSoundMetersPerSecond));

    snapshot.preDelaySeconds = std::clamp((2.0 * minimumWallDistanceMeters) / speedOfSoundMetersPerSecond, 0.002, 0.12);

    // Keep strongest early reflection taps (up to 16), then order by arrival delay for cache-friendly tapped delay
    // reads.
    std::sort(candidateTaps.begin(), candidateTaps.begin() + static_cast<std::ptrdiff_t>(candidateTapCount),
              [](const AcousticEarlyReflectionTap& left, const AcousticEarlyReflectionTap& right) noexcept {
                  return left.lowFrequencyGain > right.lowFrequencyGain;
              });
    const std::size_t selectedCount = std::min<std::size_t>(candidateTapCount, maximumAcousticEarlyReflectionTaps);
    std::sort(candidateTaps.begin(), candidateTaps.begin() + static_cast<std::ptrdiff_t>(selectedCount),
              [](const AcousticEarlyReflectionTap& left, const AcousticEarlyReflectionTap& right) noexcept {
                  return left.delaySeconds < right.delaySeconds;
              });

    double earlyEnergySum = 0.0;
    for (std::size_t tapIndex = 0U; tapIndex < selectedCount; ++tapIndex) {
        snapshot.earlyReflections[tapIndex] = candidateTaps[tapIndex];
        earlyEnergySum += candidateTaps[tapIndex].lowFrequencyGain * candidateTaps[tapIndex].lowFrequencyGain;
    }
    snapshot.activeEarlyReflectionCount = static_cast<std::uint32_t>(selectedCount);
    snapshot.earlyReflectionEnergyGain =
        selectedCount > 0U ? std::clamp(std::sqrt(earlyEnergySum / static_cast<double>(selectedCount)), 0.0, 1.0) : 0.0;

    // Late diffuse reverberation requires opposing walls or overhead enclosure beyond flat-ground lower-hemisphere
    // hits.
    const double confinementGate = smoothStepRange(
        0.08, 0.85, 0.60 * snapshot.opposingWallChordFraction + 0.40 * snapshot.upperHemisphereEnclosureFraction);
    const double reflectivityFactor = 1.0 - snapshot.effectiveAreaLowFrequencyAbsorptionFraction;
    snapshot.lateReverbWetGain = std::clamp(
        atmosphericTransmission * confinementGate * std::sqrt(std::max(reflectivityFactor, 0.0)) * 0.85, 0.0, 0.85);
    return snapshot;
}

std::size_t evaluatePointSourceImageReflections(
    const surfaceOcclusion::SignedDistanceFieldQuery& query, const AcousticEnvironmentSnapshot& environmentSnapshot,
    glm::dvec3 sourcePositionChartMeters, glm::dvec3 listenerPositionChartMeters, glm::dvec3 listenerRightChartUnit,
    glm::dvec3 listenerUpChartUnit, glm::dvec3 listenerForwardChartUnit,
    std::span<AcousticEarlyReflectionTap> outputTaps, double atmosphericPressureScale) noexcept {
    if (outputTaps.empty() || environmentSnapshot.activeEarlyReflectionCount == 0U ||
        environmentSnapshot.atmosphericAcousticTransmissionGain <= 1.0e-5) {
        return 0U;
    }
    const OrthonormalListenerFrame listenerFrame =
        buildListenerFrame(listenerRightChartUnit, listenerUpChartUnit, listenerForwardChartUnit);
    const double lowAirAbsorption = computeAtmosphericIntensityAbsorptionPerMeter(
        atmosphericIntensityAbsorptionLowFrequencyPerMeter, atmosphericPressureScale);
    const double highAirAbsorption = computeAtmosphericIntensityAbsorptionPerMeter(
        atmosphericIntensityAbsorptionHighFrequencyPerMeter, atmosphericPressureScale);
    const double lowReflectivity =
        std::sqrt(std::max(1.0 - environmentSnapshot.meanSurfaceLowFrequencyAbsorptionFraction, 0.0));
    const double highReflectivity =
        std::sqrt(std::max(1.0 - environmentSnapshot.meanSurfaceHighFrequencyAbsorptionFraction, 0.0));

    std::size_t emittedCount = 0U;
    const std::size_t candidateLimit =
        std::min<std::size_t>(environmentSnapshot.activeEarlyReflectionCount, maximumAcousticEarlyReflectionTaps);
    for (std::size_t tapIndex = 0U; tapIndex < candidateLimit && emittedCount < outputTaps.size(); ++tapIndex) {
        const AcousticEarlyReflectionTap& surfaceTap = environmentSnapshot.earlyReflections[tapIndex];
        if (!surfaceTap.valid) {
            continue;
        }
        const glm::dvec3 planeNormalUnit = surfaceTap.reflectionNormalChartUnit;
        const double sourcePlaneDistance =
            glm::dot(sourcePositionChartMeters - surfaceTap.reflectionPointChartMeters, planeNormalUnit);
        const double listenerPlaneDistance =
            glm::dot(listenerPositionChartMeters - surfaceTap.reflectionPointChartMeters, planeNormalUnit);
        if (sourcePlaneDistance <= 0.1 || listenerPlaneDistance <= 0.1) {
            continue;
        }

        // Allen & Berkley (1979) first-order image source mirrored across the local tangent wall plane.
        const glm::dvec3 mirroredSourcePosition =
            sourcePositionChartMeters - 2.0 * sourcePlaneDistance * planeNormalUnit;
        const glm::dvec3 mirrorToListener = listenerPositionChartMeters - mirroredSourcePosition;
        const double denominator = glm::dot(mirrorToListener, planeNormalUnit);
        if (denominator <= 1.0e-5) {
            continue;
        }
        const double segmentFraction = sourcePlaneDistance / denominator;
        if (segmentFraction <= 0.01 || segmentFraction >= 0.99) {
            continue;
        }
        const glm::dvec3 specularPoint = mirroredSourcePosition + mirrorToListener * segmentFraction;
        const glm::dvec3 listenerToSpecular = specularPoint - listenerPositionChartMeters;
        const double listenerLegMeters = glm::length(listenerToSpecular);
        const double sourceLegMeters = glm::length(specularPoint - sourcePositionChartMeters);
        const double totalPathMeters = listenerLegMeters + sourceLegMeters;
        if (!(listenerLegMeters > minimumEarlyReflectionDistanceMeters) || !(totalPathMeters > 0.5)) {
            continue;
        }

        const glm::dvec3 listenerRayUnit = listenerToSpecular / listenerLegMeters;
        const surfaceOcclusion::SignedDistanceRayHit listenerVisibilityCheck = surfaceOcclusion::traceSignedDistanceRay(
            query, listenerPositionChartMeters, listenerRayUnit, listenerLegMeters + 0.5);
        if (!listenerVisibilityCheck.hit ||
            std::abs(listenerVisibilityCheck.distanceMeters - listenerLegMeters) > 2.5) {
            continue;
        }
        if (sourceLegMeters > minimumEarlyReflectionDistanceMeters) {
            const glm::dvec3 sourceRayUnit = (specularPoint - sourcePositionChartMeters) / sourceLegMeters;
            const surfaceOcclusion::SignedDistanceRayHit sourceVisibilityCheck =
                surfaceOcclusion::traceSignedDistanceRay(query, sourcePositionChartMeters, sourceRayUnit,
                                                         sourceLegMeters + 0.5);
            if (!sourceVisibilityCheck.hit || std::abs(sourceVisibilityCheck.distanceMeters - sourceLegMeters) > 2.5) {
                continue;
            }
        }

        const double geometricGain = 1.0 / (1.0 + 0.25 * totalPathMeters);
        const glm::dvec3 arrivalListenerUnit = projectIntoListenerFrame(listenerFrame, listenerRayUnit);
        outputTaps[emittedCount++] = AcousticEarlyReflectionTap{
            .reflectionPointChartMeters = specularPoint,
            .reflectionNormalChartUnit = planeNormalUnit,
            .arrivalDirectionListenerUnit = arrivalListenerUnit,
            .pathLengthMeters = totalPathMeters,
            .delaySeconds = totalPathMeters / environmentSnapshot.speedOfSoundMetersPerSecond,
            .lowFrequencyGain = environmentSnapshot.atmosphericAcousticTransmissionGain * geometricGain *
                                lowReflectivity * computeAirAmplitudeTransmission(totalPathMeters, lowAirAbsorption),
            .highFrequencyGain = environmentSnapshot.atmosphericAcousticTransmissionGain * geometricGain *
                                 highReflectivity * computeAirAmplitudeTransmission(totalPathMeters, highAirAbsorption),
            .stereoPan = std::clamp(arrivalListenerUnit.x, -1.0, 1.0),
            .valid = true,
        };
    }

    std::sort(outputTaps.begin(), outputTaps.begin() + static_cast<std::ptrdiff_t>(emittedCount),
              [](const AcousticEarlyReflectionTap& left, const AcousticEarlyReflectionTap& right) noexcept {
                  return left.delaySeconds < right.delaySeconds;
              });
    return emittedCount;
}

AcousticEnvironmentSnapshot smoothAcousticEnvironmentSnapshot(const AcousticEnvironmentSnapshot& previousSnapshot,
                                                              const AcousticEnvironmentSnapshot& targetSnapshot,
                                                              double deltaSeconds,
                                                              double smoothingTimeConstantSeconds) noexcept {
    if (!(deltaSeconds > 0.0) || !(smoothingTimeConstantSeconds > 1.0e-5) || previousSnapshot.tracedRayCount == 0U) {
        return targetSnapshot;
    }
    const double alpha = 1.0 - std::exp(-deltaSeconds / smoothingTimeConstantSeconds);
    const auto blend = [alpha](double previousValue, double targetValue) noexcept {
        return previousValue + (targetValue - previousValue) * alpha;
    };

    AcousticEnvironmentSnapshot smoothed = targetSnapshot;
    smoothed.enclosureFraction = blend(previousSnapshot.enclosureFraction, targetSnapshot.enclosureFraction);
    smoothed.skyEscapeFraction = blend(previousSnapshot.skyEscapeFraction, targetSnapshot.skyEscapeFraction);
    smoothed.upperHemisphereEnclosureFraction =
        blend(previousSnapshot.upperHemisphereEnclosureFraction, targetSnapshot.upperHemisphereEnclosureFraction);
    smoothed.opposingWallChordFraction =
        blend(previousSnapshot.opposingWallChordFraction, targetSnapshot.opposingWallChordFraction);
    smoothed.meanFreePathMeters = blend(previousSnapshot.meanFreePathMeters, targetSnapshot.meanFreePathMeters);
    smoothed.lowFrequencyReverberationTimeSeconds = blend(previousSnapshot.lowFrequencyReverberationTimeSeconds,
                                                          targetSnapshot.lowFrequencyReverberationTimeSeconds);
    smoothed.highFrequencyReverberationTimeSeconds = blend(previousSnapshot.highFrequencyReverberationTimeSeconds,
                                                           targetSnapshot.highFrequencyReverberationTimeSeconds);
    smoothed.preDelaySeconds = blend(previousSnapshot.preDelaySeconds, targetSnapshot.preDelaySeconds);
    smoothed.earlyReflectionEnergyGain =
        blend(previousSnapshot.earlyReflectionEnergyGain, targetSnapshot.earlyReflectionEnergyGain);
    smoothed.lateReverbWetGain = blend(previousSnapshot.lateReverbWetGain, targetSnapshot.lateReverbWetGain);
    return smoothed;
}

} // namespace derivean::engine::surfaceAcoustics
