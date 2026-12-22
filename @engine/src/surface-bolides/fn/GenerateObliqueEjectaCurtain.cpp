#include "surface-bolides/fn/InternalBallisticEjectaSpawning.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/ClassifyBolideMeteorite.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <numbers>

namespace derivean::engine::surfaceBolides::detail {
namespace {

using namespace simulation::crustalImpacts;

[[nodiscard]] double applySmoothBallisticSpeedCeiling(double rawSpeedMetersPerSecond,
                                                      double minimumSpeedMetersPerSecond,
                                                      double maximumSpeedMetersPerSecond) noexcept {
    const double clampedFloor = std::max(rawSpeedMetersPerSecond, minimumSpeedMetersPerSecond);
    const double speedSpan = std::max(maximumSpeedMetersPerSecond - minimumSpeedMetersPerSecond, 1.0);
    const double normalizedSpeed = (clampedFloor - minimumSpeedMetersPerSecond) / speedSpan;
    constexpr double linearThreshold = 0.65;
    if (normalizedSpeed <= linearThreshold) {
        return clampedFloor;
    }
    constexpr double tailSpan = 1.0 - linearThreshold;
    const double compressedFraction =
        linearThreshold + tailSpan * std::tanh((normalizedSpeed - linearThreshold) / tailSpan);
    return minimumSpeedMetersPerSecond + speedSpan * compressedFraction;
}

[[nodiscard]] double sampleObliqueEjectaAzimuthRadians(double impactAngleRadians, std::uint64_t& hashState) noexcept {
    const auto harmonics = computeObliqueEjectaHarmonicCoefficients(impactAngleRadians);
    if (harmonics.dipoleCoefficient == 0.0 && harmonics.quadrupoleCoefficient == 0.0) {
        hashState = advanceDeterministicImpactHash(hashState);
        return 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashState);
    }
    const double maximumWeight =
        1.0 + std::abs(harmonics.dipoleCoefficient) + std::abs(harmonics.quadrupoleCoefficient);
    for (int attempt = 0; attempt < 24; ++attempt) {
        hashState = advanceDeterministicImpactHash(hashState);
        const double candidateAzimuth = 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashState);
        hashState = advanceDeterministicImpactHash(hashState);
        const double acceptanceSample = hashToUnitOpenClosedDouble(hashState) * maximumWeight;
        if (acceptanceSample <= evaluateObliqueEjectaAzimuthalModulation(candidateAzimuth, impactAngleRadians)) {
            return candidateAzimuth;
        }
    }
    hashState = advanceDeterministicImpactHash(hashState);
    return 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashState);
}

[[nodiscard]] double selectZoneQuantizedVoxelEdgeMeters(double normalizedLaunchRadius, double sizeRoll,
                                                        bool allowLargeBoulders, bool allowOneMeterBoulders) noexcept {
    const double largeEdge = allowLargeBoulders ? 0.75 : 0.50;
    const double monolithicEdge = allowOneMeterBoulders ? 1.00 : largeEdge;
    if (normalizedLaunchRadius < 0.40) {
        return sizeRoll < 0.84 ? localBolideVoxelMinimumEdgeMeters : (sizeRoll < 0.96 ? 0.50 : largeEdge);
    }
    if (normalizedLaunchRadius <= 0.72) {
        if (sizeRoll < 0.52) {
            return localBolideVoxelMinimumEdgeMeters;
        }
        return sizeRoll < 0.78 ? 0.50 : (sizeRoll < 0.92 ? largeEdge : monolithicEdge);
    }
    if (sizeRoll < 0.44) {
        return localBolideVoxelMinimumEdgeMeters;
    }
    return sizeRoll < 0.72 ? 0.50 : (sizeRoll < 0.89 ? largeEdge : monolithicEdge);
}

[[nodiscard]] double computeSizeCorrelatedLaunchSpeedMetersPerSecond(int spanCells, double normalizedLaunchRadius,
                                                                     double craterVelocityFactor,
                                                                     double gravitySpeedScale, double speedJitter,
                                                                     double obliqueSpeedModulation,
                                                                     double rangeSpeedCap) noexcept {
    const double softenedRadialFactor = (0.45 + 0.94) / (0.45 + normalizedLaunchRadius);
    double rawSpeed = 0.0;
    double minimumSpeed = ejectaMinimumLaunchSpeedMetersPerSecond * gravitySpeedScale;
    double maximumSpeed = ejectaMaximumLaunchSpeedMetersPerSecond * gravitySpeedScale;
    if (spanCells == 1) {
        rawSpeed = 8.8 * craterVelocityFactor * gravitySpeedScale * std::pow(softenedRadialFactor, 1.48) * speedJitter *
                   obliqueSpeedModulation;
        minimumSpeed = (normalizedLaunchRadius < 0.40 ? 18.0 : 8.5) * gravitySpeedScale;
    } else if (spanCells == 2) {
        rawSpeed = 7.4 * craterVelocityFactor * gravitySpeedScale * std::pow(softenedRadialFactor, 1.05) * speedJitter *
                   obliqueSpeedModulation;
        minimumSpeed = 9.0 * gravitySpeedScale;
        maximumSpeed = 24.0 * gravitySpeedScale;
    } else if (spanCells == 3) {
        rawSpeed = 6.2 * craterVelocityFactor * gravitySpeedScale * std::pow(softenedRadialFactor, 0.92) * speedJitter *
                   obliqueSpeedModulation;
        minimumSpeed = 7.5 * gravitySpeedScale;
        maximumSpeed = 19.5 * gravitySpeedScale;
    } else {
        rawSpeed = 5.4 * craterVelocityFactor * gravitySpeedScale * std::pow(softenedRadialFactor, 0.85) * speedJitter *
                   obliqueSpeedModulation;
        maximumSpeed = 16.0 * gravitySpeedScale;
    }
    const double effectiveMaximumSpeed = std::max(minimumSpeed + 2.0, std::min(maximumSpeed, rangeSpeedCap));
    return applySmoothBallisticSpeedCeiling(rawSpeed, minimumSpeed, effectiveMaximumSpeed);
}

} // namespace

std::vector<EjectaLaunchCandidate> generateObliqueEjectaLaunchCandidates(const ObliqueEjectaCurtainInputs& inputs) {
    const UpcomingBolideForecast& forecast = inputs.forecast;
    const core::Vector3Double normalCore = core::normalizeVector(forecast.impactDirectionUnit);
    core::Vector3Double downrangeCore{};
    core::Vector3Double crossrangeCore{};
    computeImpactDownrangeAxes(normalCore, forecast.impactAzimuthRadians, downrangeCore, crossrangeCore);
    const glm::dvec3 normalUnit{normalCore.coordinateX, normalCore.coordinateY, normalCore.coordinateZ};
    const glm::dvec3 downrangeUnit{downrangeCore.coordinateX, downrangeCore.coordinateY, downrangeCore.coordinateZ};
    const glm::dvec3 crossrangeUnit{crossrangeCore.coordinateX, crossrangeCore.coordinateY, crossrangeCore.coordinateZ};

    const double semiMajorFactor = computeObliqueCraterSemiMajorFactor(
        forecast.impactAngleRadians, static_cast<double>(forecast.predictedCrater.complexityBlend));
    const double semiMajorMeters = inputs.rimRadiusMeters * semiMajorFactor;
    const double semiMinorMeters = inputs.rimRadiusMeters / semiMajorFactor;
    const double gravitySpeedScale = std::sqrt(inputs.safeGravityMetersPerSecondSquared / 9.81);
    const double craterVelocityFactor = std::clamp(std::sqrt(inputs.rimRadiusMeters / 16.0), 0.72, 1.35);
    const double curtainExcavationDurationSeconds = std::clamp(
        computeMaxwellCraterExcavationDurationSeconds(inputs.rimRadiusMeters, inputs.safeGravityMetersPerSecondSquared),
        ejectaCurtainMinimumDelayDurationSeconds, ejectaCurtainMaximumDelayDurationSeconds);
    const double obliqueMomentumProgress =
        forecast.impactAngleRadians < obliqueEjectaThresholdRadians
            ? std::clamp((obliqueEjectaThresholdRadians - forecast.impactAngleRadians) / obliqueEjectaThresholdRadians,
                         0.0, 1.0)
            : 0.0;
    const double peakShockKelvin =
        std::max(forecast.predictedPeakShockFloorTemperatureKelvin, inputs.safeAmbientKelvin + 600.0);
    const double maximumRangeMeters =
        std::min(maximumBallisticEjectaDepositionRangeMeters, std::max(140.0, 12.0 * inputs.rimRadiusMeters));
    const double rangeSpeedCap = std::sqrt(inputs.safeGravityMetersPerSecondSquared * maximumRangeMeters);
    const bool allowLargeBoulders = forecast.projectileDiameterMeters >= 1.2 || inputs.rimRadiusMeters >= 10.0;
    const bool allowOneMeterBoulders = forecast.projectileDiameterMeters >= 1.5 || inputs.rimRadiusMeters >= 12.0;
    constexpr double degreesToRadians = std::numbers::pi / 180.0;

    const BolideMeteoriteProfile meteoriteProfile =
        describeBolideMeteoriteProfile(resolveEffectiveBolideMeteoriteClass(forecast));
    std::uint64_t hashState =
        advanceDeterministicImpactHash(inputs.planetSeed ^ forecast.eventIdentifier ^ 0xE7EC7A001ULL);
    std::vector<EjectaLaunchCandidate> candidates;
    candidates.reserve(inputs.desiredCount);

    for (std::size_t voxelIndex = 0U; voxelIndex < inputs.desiredCount; ++voxelIndex) {
        hashState = advanceDeterministicImpactHash(hashState);
        const double normalizedLaunchRadius = 0.04 + 0.90 * std::pow(hashToUnitOpenClosedDouble(hashState), 0.58);
        const double launchDelaySeconds =
            curtainExcavationDurationSeconds *
            std::pow(std::clamp(normalizedLaunchRadius, 0.0, 1.0), ejectaCurtainLaunchDelayExponent);
        const double azimuthFromDownrange = sampleObliqueEjectaAzimuthRadians(forecast.impactAngleRadians, hashState);
        const double cosineAzimuth = std::cos(azimuthFromDownrange);
        const double sineAzimuth = std::sin(azimuthFromDownrange);
        const glm::dvec3 radialOutwardTangent =
            glm::normalize(downrangeUnit * cosineAzimuth + crossrangeUnit * sineAzimuth);

        hashState = advanceDeterministicImpactHash(hashState);
        const float voxelEdgeMeters = static_cast<float>(selectZoneQuantizedVoxelEdgeMeters(
            normalizedLaunchRadius, hashToUnitOpenClosedDouble(hashState), allowLargeBoulders, allowOneMeterBoulders));
        const int spanCells = std::clamp<int>(
            static_cast<int>(std::lround(static_cast<double>(voxelEdgeMeters) * depositedVoxelCellsPerMeter)), 1, 4);

        hashState = advanceDeterministicImpactHash(hashState);
        const double speedJitter = 0.80 + 0.40 * hashToUnitOpenClosedDouble(hashState);
        const double obliqueSpeedModulation = 1.0 + 0.22 * obliqueMomentumProgress * cosineAzimuth;
        const double launchSpeedMetersPerSecond = computeSizeCorrelatedLaunchSpeedMetersPerSecond(
            spanCells, normalizedLaunchRadius, craterVelocityFactor, gravitySpeedScale, speedJitter,
            obliqueSpeedModulation, rangeSpeedCap);

        hashState = advanceDeterministicImpactHash(hashState);
        const double elevationRoll = hashToUnitOpenClosedDouble(hashState);
        const double obliqueForwardTiltRadians =
            (forecast.impactAngleRadians < obliqueEjectaThresholdRadians && cosineAzimuth > 0.0)
                ? (-0.14 * cosineAzimuth)
                : 0.0;
        double elevationAngleRadians = 0.0;
        if (spanCells > 1) {
            const double boulderDegrees = 52.0 + (elevationRoll - 0.5) * 20.0;
            elevationAngleRadians = std::clamp(boulderDegrees * degreesToRadians + obliqueForwardTiltRadians,
                                               36.0 * degreesToRadians, 64.0 * degreesToRadians);
        } else {
            const double innerCoreBlend = 1.0 - evaluateCubicSmoothstep(0.36, 0.60, normalizedLaunchRadius);
            const double fineDegrees =
                (54.0 + 9.0 * innerCoreBlend) + (elevationRoll - 0.5) * (20.0 + 2.0 * innerCoreBlend);
            elevationAngleRadians = std::clamp(fineDegrees * degreesToRadians + obliqueForwardTiltRadians,
                                               42.0 * degreesToRadians, 76.0 * degreesToRadians);
        }

        const double horizontalSpeed = launchSpeedMetersPerSecond * std::cos(elevationAngleRadians);
        const double verticalSpeed = launchSpeedMetersPerSecond * std::sin(elevationAngleRadians);
        const double approximateFlightSeconds =
            std::clamp((2.0 * verticalSpeed) / inputs.safeGravityMetersPerSecondSquared,
                       minimumBallisticEjectaFlightDurationSeconds, maximumBallisticEjectaFlightDurationSeconds);
        const StratigraphicEjectaMaterial material = resolveStratigraphicEjectaMaterial(
            normalizedLaunchRadius, inputs.safeAmbientKelvin, peakShockKelvin, inputs.targetMatteAlbedoRgb,
            inputs.speciesCatalog, meteoriteProfile, hashState);

        hashState = advanceDeterministicImpactHash(hashState);
        const glm::dvec3 launchWorldPosition =
            inputs.impactGroundWorldPositionMeters +
            downrangeUnit * (normalizedLaunchRadius * semiMajorMeters * cosineAzimuth) +
            crossrangeUnit * (normalizedLaunchRadius * semiMinorMeters * sineAzimuth) +
            normalUnit * (0.5 * static_cast<double>(voxelEdgeMeters) + 0.35);
        const glm::dvec3 approximateLandingUnit =
            glm::normalize(launchWorldPosition + radialOutwardTangent * (horizontalSpeed * approximateFlightSeconds));
        glm::dvec2 landingChartMeters{0.0, 0.0};
        if (!projectDirectionToPatchChartMeters(inputs.chartAnchor.east, inputs.chartAnchor.up,
                                                inputs.chartAnchor.south, approximateLandingUnit,
                                                inputs.safeRadiusMeters, landingChartMeters)) {
            continue;
        }
        const std::int32_t baseCellX = static_cast<std::int32_t>(std::floor(
            landingChartMeters.x * depositedVoxelCellsPerMeter - 0.5 * static_cast<double>(spanCells) + 0.5));
        const std::int32_t baseCellY = static_cast<std::int32_t>(std::floor(
            landingChartMeters.y * depositedVoxelCellsPerMeter - 0.5 * static_cast<double>(spanCells) + 0.5));
        candidates.push_back(EjectaLaunchCandidate{
            .originalIndex = voxelIndex,
            .launchWorldPositionMeters = launchWorldPosition,
            .launchDelaySeconds = launchDelaySeconds,
            .approximateFlightSeconds = approximateFlightSeconds,
            .rawVerticalSpeedMetersPerSecond = verticalSpeed,
            .initialBaseCellX = baseCellX,
            .initialBaseCellY = baseCellY,
            .voxelEdgeMeters = voxelEdgeMeters,
            .material = material,
            .materialSeed = static_cast<std::uint32_t>(hashState & 0xFFFFFFFFULL),
        });
    }
    return candidates;
}

} // namespace derivean::engine::surfaceBolides::detail
