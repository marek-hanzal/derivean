// Cohesive Day-Time bolide 3D voxel geometry builder (~361 lines): generates deterministic irregular 3D bolide voxel
// clusters, permanent shock-heated crater excavation edits, Housen & Holsapple (2011) oblique ballistic ejecta, and
// camera-facing GPU voxel instances with far-approach visibility convergence.
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/gtc/quaternion.hpp>
#include <numbers>

namespace derivean::engine::surfaceBolides {
namespace {

using namespace simulation::crustalImpacts;

[[nodiscard]] double quantizeVoxelEdgeMeters(double rawEdgeMeters) noexcept {
    const double steps = std::max(1.0, std::ceil(rawEdgeMeters / localBolideVoxelMinimumEdgeMeters));
    return steps * localBolideVoxelMinimumEdgeMeters;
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
        const double modulation = evaluateObliqueEjectaAzimuthalModulation(candidateAzimuth, impactAngleRadians);
        if (acceptanceSample <= modulation) {
            return candidateAzimuth;
        }
    }
    hashState = advanceDeterministicImpactHash(hashState);
    return 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashState);
}

} // namespace

std::vector<BolideClusterVoxelOffset> buildBolideClusterVoxels(std::uint64_t seed, double projectileDiameterMeters) {
    const double safeDiameter = std::max(projectileDiameterMeters, localBolideMinimumDiameterMeters);
    const double voxelEdgeMeters = quantizeVoxelEdgeMeters(safeDiameter / 4.2);
    const double semiAxisFirst = 0.52 * safeDiameter;
    const double semiAxisSecond = 0.44 * safeDiameter;
    const double semiAxisThird = 0.38 * safeDiameter;
    const int halfSpanCells = std::clamp(static_cast<int>(std::ceil(semiAxisFirst / voxelEdgeMeters)), 1, 3);

    std::uint64_t hashState = advanceDeterministicImpactHash(seed ^ 0x4CF5AD432745937FULL);
    std::vector<BolideClusterVoxelOffset> voxels;
    voxels.reserve(64U);

    for (int offsetZ = -halfSpanCells; offsetZ <= halfSpanCells; ++offsetZ) {
        for (int offsetY = -halfSpanCells; offsetY <= halfSpanCells; ++offsetY) {
            for (int offsetX = -halfSpanCells; offsetX <= halfSpanCells; ++offsetX) {
                const double localX = static_cast<double>(offsetX) * voxelEdgeMeters;
                const double localY = static_cast<double>(offsetY) * voxelEdgeMeters;
                const double localZ = static_cast<double>(offsetZ) * voxelEdgeMeters;
                const double normalizedSquared = (localX * localX) / (semiAxisFirst * semiAxisFirst) +
                                                 (localY * localY) / (semiAxisSecond * semiAxisSecond) +
                                                 (localZ * localZ) / (semiAxisThird * semiAxisThird);
                hashState = advanceDeterministicImpactHash(hashState);
                const double surfaceJitter = 0.72 + 0.42 * hashToUnitOpenClosedDouble(hashState);
                if (normalizedSquared <= surfaceJitter) {
                    voxels.push_back(BolideClusterVoxelOffset{
                        .localOffsetMeters = {static_cast<float>(localX), static_cast<float>(localY),
                                              static_cast<float>(localZ)},
                        .voxelEdgeMeters = static_cast<float>(voxelEdgeMeters),
                        .materialSeed = static_cast<std::uint32_t>(hashState & 0xFFFFFFFFULL),
                    });
                }
            }
        }
    }

    if (voxels.size() < 8U) {
        voxels.clear();
        const float halfStep = 0.5f * static_cast<float>(voxelEdgeMeters);
        for (int cornerIndex = 0; cornerIndex < 8; ++cornerIndex) {
            hashState = advanceDeterministicImpactHash(hashState);
            voxels.push_back(BolideClusterVoxelOffset{
                .localOffsetMeters = {(cornerIndex & 1) ? halfStep : -halfStep,
                                      (cornerIndex & 2) ? halfStep : -halfStep,
                                      (cornerIndex & 4) ? halfStep : -halfStep},
                .voxelEdgeMeters = static_cast<float>(voxelEdgeMeters),
                .materialSeed = static_cast<std::uint32_t>(hashState & 0xFFFFFFFFULL),
            });
        }
    }
    if (voxels.size() > 64U) {
        std::ranges::sort(voxels,
                          [](const BolideClusterVoxelOffset& left, const BolideClusterVoxelOffset& right) noexcept {
                              return glm::dot(left.localOffsetMeters, left.localOffsetMeters) <
                                     glm::dot(right.localOffsetMeters, right.localOffsetMeters);
                          });
        voxels.resize(64U);
    }
    return voxels;
}

PersistentBolideCraterEdit buildPersistentBolideCraterEdit(const UpcomingBolideForecast& forecast,
                                                           double planetRadiusMeters,
                                                           double ambientSurfaceTemperatureKelvin,
                                                           const glm::vec3& targetMatteAlbedoRgb,
                                                           const BolideSpeciesCatalog& speciesCatalog) noexcept {
    const PreparedObliqueCraterGeometry preparedGeometry = prepareObliqueCraterGeometry(forecast.predictedCrater);
    const double safeRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
    const double outerRadiusMeters = preparedGeometry.outerBoundingRadiusMeters;
    const double angularExtentRadians = std::min((outerRadiusMeters * 1.06 + 4.0) / safeRadiusMeters, std::numbers::pi);
    const double rimRadiusMeters = std::max(preparedGeometry.rimRadiusMeters, 2.0);

    // Crater floor melt sheet is predominantly shocked target silicate rock blended with projectile vapor/melt.
    const double floorDensity = speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter;
    const double floorSpecificHeat = speciesCatalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin;
    const double emissivity =
        forecast.isMetallicIron
            ? (0.75 * bolideSilicateRadiativeEmissivity + 0.25 * bolideMetallicIronRadiativeEmissivity)
            : bolideSilicateRadiativeEmissivity;
    const double effectiveRadiatingCrustMeters = std::clamp(0.0008 * rimRadiusMeters, 0.005, 0.024);
    const double coolingRateCoefficient =
        (3.0 * emissivity * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) /
        (std::max(floorDensity, 1000.0) * std::max(floorSpecificHeat, 300.0) * effectiveRadiatingCrustMeters);

    const glm::vec3 ironTint{0.075f, 0.076f, 0.082f};
    const glm::vec3 quenchedFloorAlbedo =
        forecast.isMetallicIron
            ? glm::mix(glm::clamp(targetMatteAlbedoRgb * 0.48f, glm::vec3{0.042f}, glm::vec3{0.072f}), ironTint, 0.45f)
            : glm::clamp(targetMatteAlbedoRgb * 0.44f, glm::vec3{0.042f, 0.040f, 0.038f},
                         glm::vec3{0.068f, 0.064f, 0.060f});
    const glm::vec3 excavatedEjectaAlbedo = glm::clamp(targetMatteAlbedoRgb * (forecast.isMetallicIron ? 0.78f : 0.72f),
                                                       glm::vec3{0.055f}, glm::vec3{0.18f});

    return PersistentBolideCraterEdit{
        .eventIdentifier = forecast.eventIdentifier,
        .impactTimestamp = forecast.impactTimestamp,
        .crater = forecast.predictedCrater,
        .preparedGeometry = preparedGeometry,
        .planetRadiusMeters = safeRadiusMeters,
        .outerBoundingRadiusMeters = outerRadiusMeters,
        .minimumNormalDot = std::cos(angularExtentRadians),
        .peakShockFloorTemperatureKelvin = forecast.predictedPeakShockFloorTemperatureKelvin,
        .ambientFloorTemperatureKelvin = std::max(ambientSurfaceTemperatureKelvin, 120.0),
        .radiativeCoolingRateCoefficient = coolingRateCoefficient,
        .impactMeltVolumeCubicMeters = forecast.predictedImpactMeltVolumeCubicMeters,
        .shockThermalEnergyJoules = 0.35 * forecast.kineticEnergyJoules *
                                    (0.40 + 0.60 * std::clamp(std::sin(forecast.impactAngleRadians), 0.05, 1.0)),
        .floorMatteAlbedoRgb = quenchedFloorAlbedo,
        .ejectaMatteAlbedoRgb = excavatedEjectaAlbedo,
        .isMetallicIron = forecast.isMetallicIron,
    };
}

void spawnBallisticEjectaVoxels(std::uint64_t planetSeed, const UpcomingBolideForecast& forecast,
                                const glm::dvec3& impactGroundWorldPositionMeters,
                                double surfaceGravityMetersPerSecondSquared, double ambientSurfaceTemperatureKelvin,
                                const glm::vec3& targetMatteAlbedoRgb, const BolideSpeciesCatalog& speciesCatalog,
                                std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxelsInOut) {
    const double rimRadiusMeters = std::max(static_cast<double>(forecast.predictedCrater.rimRadiusMeters), 4.0);
    const std::size_t desiredCount = std::clamp<std::size_t>(
        220U + static_cast<std::size_t>(std::lround(60.0 * forecast.projectileDiameterMeters)), 220U, 880U);
    if (ejectaVoxelsInOut.size() + desiredCount > maximumActiveBallisticEjectaVoxels) {
        const std::size_t excessCount = (ejectaVoxelsInOut.size() + desiredCount) - maximumActiveBallisticEjectaVoxels;
        const std::size_t eraseCount = std::min(excessCount, ejectaVoxelsInOut.size());
        ejectaVoxelsInOut.erase(ejectaVoxelsInOut.begin(),
                                ejectaVoxelsInOut.begin() + static_cast<std::ptrdiff_t>(eraseCount));
    }

    const core::Vector3Double normalCore = core::normalizeVector(forecast.impactDirectionUnit);
    core::Vector3Double downrangeCore{};
    core::Vector3Double crossrangeCore{};
    computeImpactDownrangeAxes(normalCore, forecast.impactAzimuthRadians, downrangeCore, crossrangeCore);
    const glm::dvec3 normalUnit{normalCore.coordinateX, normalCore.coordinateY, normalCore.coordinateZ};
    const glm::dvec3 downrangeUnit{downrangeCore.coordinateX, downrangeCore.coordinateY, downrangeCore.coordinateZ};
    const glm::dvec3 crossrangeUnit{crossrangeCore.coordinateX, crossrangeCore.coordinateY, crossrangeCore.coordinateZ};

    const double semiMajorFactor = computeObliqueCraterSemiMajorFactor(forecast.impactAngleRadians);
    const double semiMajorMeters = rimRadiusMeters * semiMajorFactor;
    const double semiMinorMeters = rimRadiusMeters / semiMajorFactor;
    const double characteristicSpeedMetersPerSecond =
        std::sqrt(std::max(surfaceGravityMetersPerSecondSquared, 0.5) * rimRadiusMeters);
    const double inverseCouplingExponent = 1.0 / ejectaCouplingExponentMu;
    const double safeAmbientKelvin = std::max(ambientSurfaceTemperatureKelvin, 120.0);
    const double peakShockKelvin =
        std::max(forecast.predictedPeakShockFloorTemperatureKelvin, safeAmbientKelvin + 600.0);

    std::uint64_t hashState = advanceDeterministicImpactHash(planetSeed ^ forecast.eventIdentifier ^ 0xE7EC7A001ULL);
    ejectaVoxelsInOut.reserve(ejectaVoxelsInOut.size() + desiredCount);

    for (std::size_t voxelIndex = 0U; voxelIndex < desiredCount; ++voxelIndex) {
        hashState = advanceDeterministicImpactHash(hashState);
        const double uniformRadius = hashToUnitOpenClosedDouble(hashState);
        const double normalizedLaunchRadius = 0.16 + 0.76 * std::sqrt(uniformRadius);
        const double azimuthFromDownrange = sampleObliqueEjectaAzimuthRadians(forecast.impactAngleRadians, hashState);

        const double cosineAzimuth = std::cos(azimuthFromDownrange);
        const double sineAzimuth = std::sin(azimuthFromDownrange);
        const double downrangeOffsetMeters = normalizedLaunchRadius * semiMajorMeters * cosineAzimuth;
        const double crossrangeOffsetMeters = normalizedLaunchRadius * semiMinorMeters * sineAzimuth;
        const glm::dvec3 radialOutwardTangent =
            glm::normalize(downrangeUnit * cosineAzimuth + crossrangeUnit * sineAzimuth);

        hashState = advanceDeterministicImpactHash(hashState);
        const double speedJitter = 0.80 + 0.40 * hashToUnitOpenClosedDouble(hashState);
        const double rawLaunchSpeed = 0.78 * characteristicSpeedMetersPerSecond *
                                      std::pow(normalizedLaunchRadius, -inverseCouplingExponent) * speedJitter;
        const double launchSpeedMetersPerSecond = std::clamp(rawLaunchSpeed, ejectaMinimumLaunchSpeedMetersPerSecond,
                                                             ejectaMaximumLaunchSpeedMetersPerSecond);

        hashState = advanceDeterministicImpactHash(hashState);
        const double baseElevationRadians = (45.0 / 180.0) * std::numbers::pi;
        const double obliqueForwardTilt =
            (forecast.impactAngleRadians < obliqueEjectaThresholdRadians && cosineAzimuth > 0.0) ? -0.14 * cosineAzimuth
                                                                                                 : 0.0;
        const double elevationAngleRadians =
            std::clamp(baseElevationRadians + obliqueForwardTilt + (hashToUnitOpenClosedDouble(hashState) - 0.5) * 0.44,
                       0.32, 1.28);

        const glm::dvec3 launchDirection = glm::normalize(radialOutwardTangent * std::cos(elevationAngleRadians) +
                                                          normalUnit * std::sin(elevationAngleRadians));

        hashState = advanceDeterministicImpactHash(hashState);
        const double rawVoxelEdge = localBolideVoxelMinimumEdgeMeters *
                                    (1.0 + 3.0 * normalizedLaunchRadius * hashToUnitOpenClosedDouble(hashState));
        const float voxelEdgeMeters = static_cast<float>(
            std::clamp(quantizeVoxelEdgeMeters(rawVoxelEdge), localBolideVoxelMinimumEdgeMeters, 1.0));

        // Inner excavation zone produces shock-heated incandescent melt/spall (1,100-2,200 K) grading to dark rock.
        hashState = advanceDeterministicImpactHash(hashState);
        const double hotFraction = 1.0 - evaluateCubicSmoothstep(0.32, 0.94, normalizedLaunchRadius);
        const double temperatureJitter = 0.90 + 0.20 * hashToUnitOpenClosedDouble(hashState);
        const double initialTemperatureKelvin = std::clamp(
            safeAmbientKelvin + (peakShockKelvin - safeAmbientKelvin) * std::pow(hotFraction, 0.65) * temperatureJitter,
            safeAmbientKelvin, 2'350.0);

        const bool ironFragment = forecast.isMetallicIron && normalizedLaunchRadius < 0.48;
        const float fragmentDensity =
            static_cast<float>(ironFragment ? speciesCatalog.metallicIronDensityKilogramsPerCubicMeter
                                            : speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter);
        const float fragmentSpecificHeat =
            static_cast<float>(ironFragment ? speciesCatalog.metallicIronSpecificHeatJoulesPerKilogramKelvin
                                            : speciesCatalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin);
        const float fragmentEmissivity = static_cast<float>(ironFragment ? bolideMetallicIronRadiativeEmissivity
                                                                         : bolideSilicateRadiativeEmissivity);
        const glm::vec3 fragmentAlbedo =
            ironFragment
                ? glm::vec3{0.082f, 0.084f, 0.090f}
                : glm::clamp(targetMatteAlbedoRgb * (0.58f + 0.35f * static_cast<float>(normalizedLaunchRadius)),
                             glm::vec3{0.048f}, glm::vec3{0.19f});

        hashState = advanceDeterministicImpactHash(hashState);
        const glm::vec3 spinAxis = glm::normalize(glm::vec3{
            static_cast<float>(hashToUnitOpenClosedDouble(hashState) * 2.0 - 1.0),
            static_cast<float>(hashToUnitOpenClosedDouble(advanceDeterministicImpactHash(hashState)) * 2.0 - 1.0),
            static_cast<float>(hashToUnitOpenClosedDouble(advanceDeterministicImpactHash(hashState + 7U)) * 2.0 - 1.0),
        });
        hashState = advanceDeterministicImpactHash(hashState);
        const float spinRate = static_cast<float>(1.5 + 8.0 * hashToUnitOpenClosedDouble(hashState));
        hashState = advanceDeterministicImpactHash(hashState);
        const double lifetimeSeconds = 26.0 + 19.0 * hashToUnitOpenClosedDouble(hashState);

        const glm::dvec3 launchWorldPosition = impactGroundWorldPositionMeters + downrangeUnit * downrangeOffsetMeters +
                                               crossrangeUnit * crossrangeOffsetMeters +
                                               normalUnit * (0.5 * static_cast<double>(voxelEdgeMeters) + 0.35);

        ejectaVoxelsInOut.push_back(ActiveBallisticEjectaVoxel{
            .worldPositionMeters = launchWorldPosition,
            .worldVelocityMetersPerSecond = launchDirection * launchSpeedMetersPerSecond,
            .spinAxisUnit = glm::length(spinAxis) > 0.1f ? spinAxis : glm::vec3{0.0f, 1.0f, 0.0f},
            .spinAngleRadians = 0.0f,
            .spinRateRadiansPerSecond = spinRate,
            .voxelEdgeMeters = voxelEdgeMeters,
            .densityKilogramsPerCubicMeter = fragmentDensity,
            .specificHeatJoulesPerKilogramKelvin = fragmentSpecificHeat,
            .radiativeEmissivity = fragmentEmissivity,
            .temperatureKelvin = static_cast<float>(initialTemperatureKelvin),
            .ambientTemperatureKelvin = static_cast<float>(safeAmbientKelvin),
            .matteAlbedoRgb = fragmentAlbedo,
            .ageSeconds = 0.0,
            .maximumLifetimeSeconds = std::min(lifetimeSeconds, localBolideMaximumEjectaLifetimeSeconds),
            .materialSeed = static_cast<std::uint32_t>(hashState & 0xFFFFFFFFULL),
            .bounceCount = 0U,
            .settled = false,
        });
    }
}

void collectDynamicSurfaceVoxelInstances(const LiveSurfaceBolideSystem& system,
                                         const glm::dvec3& observerWorldPositionMeters,
                                         std::vector<DynamicSurfaceVoxelInstance>& instancesOut) {
    instancesOut.clear();
    instancesOut.reserve(system.ejectaVoxels.size() + system.incomingBolides.size() * 32U);

    for (const auto& bolide : system.incomingBolides) {
        if (bolide.impacted) {
            continue;
        }
        const double leadTimeSeconds =
            bolideTimestampDifferenceSeconds(bolide.forecast.impactTimestamp, system.currentTimestamp);
        if (leadTimeSeconds < -0.05 || leadTimeSeconds > localBolideApproachVisibilitySeconds) {
            continue;
        }

        const double observerDistanceMeters =
            glm::length(bolide.currentWorldPositionMeters - observerWorldPositionMeters);
        double visualScale = 1.0;
        if (observerDistanceMeters > localBolideFarVisibilityConvergenceDistanceMeters) {
            const double farBlend =
                evaluateQuinticSmoothstep(localBolideFarVisibilityConvergenceDistanceMeters,
                                          localBolideFarVisibilityFullDistanceMeters, observerDistanceMeters);
            const double desiredDiameterMeters = observerDistanceMeters * localBolideMinimumFarAngularDiameterRadians;
            const double scaleTarget =
                std::max(1.0, desiredDiameterMeters / std::max(bolide.forecast.projectileDiameterMeters, 0.5));
            visualScale = 1.0 + farBlend * (scaleTarget - 1.0);
        }

        const double localSpinClockSeconds = static_cast<double>(system.currentTimestamp.wholeSeconds % 604'800) +
                                             system.currentTimestamp.fractionalSeconds;
        const float spinAngleRadians = static_cast<float>(
            std::remainder(bolide.spinRateRadiansPerSecond * localSpinClockSeconds, 2.0 * std::numbers::pi));
        const glm::quat bodyOrientation = glm::angleAxis(spinAngleRadians, glm::vec3(bolide.spinAxisUnit));

        for (const auto& clusterVoxel : bolide.clusterVoxels) {
            const glm::dvec3 scaledLocalOffset = glm::dvec3(clusterVoxel.localOffsetMeters) * visualScale;
            const glm::dvec3 rotatedOffset = glm::dvec3(bodyOrientation * glm::vec3(scaledLocalOffset));
            instancesOut.push_back(DynamicSurfaceVoxelInstance{
                .worldPositionMeters = bolide.currentWorldPositionMeters + rotatedOffset,
                .worldOrientation = bodyOrientation,
                .voxelEdgeMeters = static_cast<float>(static_cast<double>(clusterVoxel.voxelEdgeMeters) * visualScale),
                .matteAlbedoRgb = bolide.voxelMatteAlbedoRgb,
                .temperatureKelvin = static_cast<float>(bolide.surfaceTemperatureKelvin),
                .materialSeed = clusterVoxel.materialSeed,
            });
        }
    }

    for (const auto& ejecta : system.ejectaVoxels) {
        const glm::quat orientation = glm::angleAxis(ejecta.spinAngleRadians, ejecta.spinAxisUnit);
        instancesOut.push_back(DynamicSurfaceVoxelInstance{
            .worldPositionMeters = ejecta.worldPositionMeters,
            .worldOrientation = orientation,
            .voxelEdgeMeters = ejecta.voxelEdgeMeters,
            .matteAlbedoRgb = ejecta.matteAlbedoRgb,
            .temperatureKelvin = ejecta.temperatureKelvin,
            .materialSeed = ejecta.materialSeed,
        });
    }
}

} // namespace derivean::engine::surfaceBolides
