// Cohesive ballistic ejecta launch & pre-targeted 0.25 m grid repose scheduler (699 lines): samples Maxwell (1977)
// excavation curtain launch delays, Housen & Holsapple (2011) oblique size-correlated ejecta velocities, Maxwell
// Z-model stratigraphic materials/temperatures, dry granular angle-of-repose talus targets in arrival order, and exact
// closed-form gravity parabolas with 0.000000 m landing snap and zero flight-time terrain queries.
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/ClassifyBolideMeteorite.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <numbers>
#include <unordered_map>

namespace derivean::engine::surfaceBolides {
namespace {

using namespace simulation::crustalImpacts;

// Physical thermal-diffusion radiating skin d = min(L / 6, sqrt(kappa * t_flight)) bounded by cube volume-to-surface
// ratio L / 6; exact k = eps * sigma / (rho * c_p * d) for dT/dt = -k * (T^4 - T_amb^4).
[[nodiscard]] double computeEjectaRadiativeCoolingCoefficient(float voxelEdgeMeters, float radiativeEmissivity,
                                                              float densityKilogramsPerCubicMeter,
                                                              float specificHeatJoulesPerKilogramKelvin,
                                                              double flightDurationSeconds) noexcept {
    const double cubeVolumeToAreaMeters =
        std::max(static_cast<double>(voxelEdgeMeters), localBolideVoxelMinimumEdgeMeters) / 6.0;
    const double diffusionSkinMeters =
        std::sqrt(silicateThermalDiffusivitySquareMetersPerSecond * std::clamp(flightDurationSeconds, 1.0, 20.0));
    const double effectiveSkinMeters = std::clamp(std::min(cubeVolumeToAreaMeters, diffusionSkinMeters), 0.001, 0.15);
    return (static_cast<double>(radiativeEmissivity) * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) /
           (std::max(static_cast<double>(densityKilogramsPerCubicMeter), 1000.0) *
            std::max(static_cast<double>(specificHeatJoulesPerKilogramKelvin), 300.0) * effectiveSkinMeters);
}

// Smooth C^1 hyperbolic speed ceiling eliminating hard clamp pileup at maximum ballistic velocity.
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
        const double modulation = evaluateObliqueEjectaAzimuthalModulation(candidateAzimuth, impactAngleRadians);
        if (acceptanceSample <= modulation) {
            return candidateAzimuth;
        }
    }
    hashState = advanceDeterministicImpactHash(hashState);
    return 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashState);
}

// Correlates discrete boulder scale with Maxwell excavation zone (Melosh 1989; Housen & Holsapple 2011):
// inner shocked core shatters predominantly into fine 0.25 m spall & melt droplets, while mid/outer zones loft
// abundant 0.50 m, 0.75 m, and 1.00 m fractured rock blocks.
[[nodiscard]] double selectZoneQuantizedVoxelEdgeMeters(double normalizedLaunchRadius, double sizeRoll,
                                                        bool allowLargeBoulders, bool allowOneMeterBoulders) noexcept {
    const double largeEdge = allowLargeBoulders ? 0.75 : 0.50;
    const double monolithicEdge = allowOneMeterBoulders ? 1.00 : largeEdge;
    if (normalizedLaunchRadius < 0.40) {
        if (sizeRoll < 0.84) {
            return localBolideVoxelMinimumEdgeMeters;
        }
        return sizeRoll < 0.96 ? 0.50 : largeEdge;
    }
    if (normalizedLaunchRadius <= 0.72) {
        if (sizeRoll < 0.52) {
            return localBolideVoxelMinimumEdgeMeters;
        }
        if (sizeRoll < 0.78) {
            return 0.50;
        }
        return sizeRoll < 0.92 ? largeEdge : monolithicEdge;
    }
    if (sizeRoll < 0.44) {
        return localBolideVoxelMinimumEdgeMeters;
    }
    if (sizeRoll < 0.72) {
        return 0.50;
    }
    return sizeRoll < 0.89 ? largeEdge : monolithicEdge;
}

struct StratigraphicEjectaMaterial {
    float densityKilogramsPerCubicMeter = 2950.0f;
    float specificHeatJoulesPerKilogramKelvin = 1200.0f;
    float radiativeEmissivity = 0.90f;
    float initialTemperatureKelvin = 1600.0f;
    glm::vec3 matteAlbedoRgb{0.10f, 0.095f, 0.09f};
    glm::vec3 secondaryMatteAlbedoRgb{0.0f, 0.0f, 0.0f};
    float secondaryInitialTemperatureKelvin = 0.0f;
};

[[nodiscard]] StratigraphicEjectaMaterial resolveStratigraphicEjectaMaterial(
    double normalizedLaunchRadius, double safeAmbientKelvin, double peakShockKelvin,
    const glm::vec3& targetMatteAlbedoRgb, const BolideSpeciesCatalog& speciesCatalog,
    const BolideMeteoriteProfile& meteoriteProfile, std::uint64_t& hashState) noexcept {
    hashState = advanceDeterministicImpactHash(hashState);
    const double temperatureRoll = hashToUnitOpenClosedDouble(hashState);
    hashState = advanceDeterministicImpactHash(hashState);
    const double originRoll = hashToUnitOpenClosedDouble(hashState);
    hashState = advanceDeterministicImpactHash(hashState);
    const float lithologicTintScale = static_cast<float>(0.93 + 0.14 * hashToUnitOpenClosedDouble(hashState));
    hashState = advanceDeterministicImpactHash(hashState);
    const double secondaryRoll = hashToUnitOpenClosedDouble(hashState);

    const glm::vec3 darkGlassMeltAlbedo =
        glm::clamp(targetMatteAlbedoRgb * (0.44f * lithologicTintScale), glm::vec3{0.036f, 0.034f, 0.033f},
                   glm::vec3{0.088f, 0.082f, 0.078f});
    glm::vec3 baseMeteoriteAlbedo = meteoriteProfile.matteAlbedoRgb;
    if (meteoriteProfile.meteoriteClass == BolideMeteoriteClass::StonyIronPallasite) {
        const float ironMatrixWeight = static_cast<float>(secondaryRoll) * 0.45f;
        baseMeteoriteAlbedo =
            glm::mix(meteoriteProfile.matteAlbedoRgb, glm::vec3{0.19f, 0.21f, 0.24f}, ironMatrixWeight);
    }
    const glm::vec3 tintedMeteoriteAlbedo =
        glm::clamp(baseMeteoriteAlbedo * lithologicTintScale, glm::vec3{0.028f}, glm::vec3{0.48f});

    double projectileOriginProbability = 0.14;
    double initialTemperatureKelvin = safeAmbientKelvin;
    glm::vec3 targetZoneAlbedo = targetMatteAlbedoRgb;
    glm::vec3 secondaryAlbedo = darkGlassMeltAlbedo;
    double secondaryTemperatureKelvin = safeAmbientKelvin;

    if (normalizedLaunchRadius < 0.40) {
        // Deep shocked core: dark glassy incandescent impact melt (1,500-2,350 K, scaling cleanly above ambient on hot
        // worlds) + meteorite projectile chunks.
        const double coreDepthProgress = std::clamp(1.0 - normalizedLaunchRadius / 0.40, 0.0, 1.0);
        const double coreFloorKelvin = std::max(1'500.0, safeAmbientKelvin);
        const double coreMinimumCeilingKelvin = coreFloorKelvin + 100.0;
        const double coreUpperBoundKelvin =
            std::max(coreMinimumCeilingKelvin, std::max(2'350.0, safeAmbientKelvin + 450.0));
        const double coreCeilingKelvin =
            std::clamp(std::max(peakShockKelvin, 1'850.0), coreMinimumCeilingKelvin, coreUpperBoundKelvin);
        const double rawCoreKelvin =
            (coreFloorKelvin + (coreCeilingKelvin - coreFloorKelvin) * std::pow(coreDepthProgress, 0.65)) *
            (0.94 + 0.12 * temperatureRoll);
        initialTemperatureKelvin = std::clamp(rawCoreKelvin, coreFloorKelvin, coreUpperBoundKelvin);
        projectileOriginProbability = 0.48;
        targetZoneAlbedo = darkGlassMeltAlbedo;
        secondaryAlbedo = tintedMeteoriteAlbedo;
        secondaryTemperatureKelvin =
            std::clamp(initialTemperatureKelvin * 0.88, safeAmbientKelvin, coreUpperBoundKelvin);
    } else if (normalizedLaunchRadius <= 0.72) {
        // Mid-excavation: darker freshly fractured basement rock (0.58-0.85 * target albedo, warm 550-1,250 K).
        const double midProgress = std::clamp((normalizedLaunchRadius - 0.40) / 0.32, 0.0, 1.0);
        const double midFloorKelvin = std::max(550.0, safeAmbientKelvin);
        const double midCeilingKelvin =
            std::max(midFloorKelvin + 80.0, std::min(1'250.0, std::max(950.0, peakShockKelvin * 0.68)));
        const double rawMidKelvin =
            (midCeilingKelvin - (midCeilingKelvin - midFloorKelvin) * midProgress) * (0.92 + 0.16 * temperatureRoll);
        initialTemperatureKelvin = std::clamp(rawMidKelvin, midFloorKelvin, std::max(1'250.0, midCeilingKelvin));
        projectileOriginProbability = 0.26;
        const float basementShade = static_cast<float>(0.58 + 0.27 * midProgress) * lithologicTintScale;
        targetZoneAlbedo = glm::clamp(targetMatteAlbedoRgb * basementShade, glm::vec3{0.045f}, glm::vec3{0.30f});
        if (secondaryRoll < 0.60) {
            secondaryAlbedo = darkGlassMeltAlbedo;
            const double midMeltFloorKelvin = std::max(1'100.0, safeAmbientKelvin);
            const double midMeltCeilingKelvin =
                std::max(midMeltFloorKelvin, std::max(1'850.0, safeAmbientKelvin + 480.0));
            secondaryTemperatureKelvin =
                std::clamp(initialTemperatureKelvin + 480.0, midMeltFloorKelvin, midMeltCeilingKelvin);
        } else {
            secondaryAlbedo = tintedMeteoriteAlbedo;
            const double midMeteoriteCeilingKelvin =
                std::max(safeAmbientKelvin, std::max(1'600.0, safeAmbientKelvin + 160.0));
            secondaryTemperatureKelvin =
                std::clamp(initialTemperatureKelvin * 1.08, safeAmbientKelvin, midMeteoriteCeilingKelvin);
        }
    } else {
        // Shallow outer rim: lighter surface regolith/crust (target albedo, cooler).
        const double outerProgress = std::clamp((normalizedLaunchRadius - 0.72) / 0.22, 0.0, 1.0);
        const double rimWarmthKelvin =
            (1.0 - 0.80 * outerProgress) * std::min(240.0, std::max(0.0, peakShockKelvin - safeAmbientKelvin) * 0.15);
        initialTemperatureKelvin = std::clamp(safeAmbientKelvin + rimWarmthKelvin * (0.85 + 0.30 * temperatureRoll),
                                              safeAmbientKelvin, std::max(safeAmbientKelvin + 250.0, 540.0));
        projectileOriginProbability = 0.14;
        const float regolithShade = static_cast<float>(0.92 + 0.14 * outerProgress) * lithologicTintScale;
        targetZoneAlbedo = glm::clamp(targetMatteAlbedoRgb * regolithShade, glm::vec3{0.055f}, glm::vec3{0.42f});
        if (secondaryRoll < 0.35) {
            secondaryAlbedo = tintedMeteoriteAlbedo;
            secondaryTemperatureKelvin = std::min(initialTemperatureKelvin + 150.0, std::max(780.0, safeAmbientKelvin));
        } else {
            secondaryAlbedo =
                glm::clamp(targetMatteAlbedoRgb * (0.64f * lithologicTintScale), glm::vec3{0.045f}, glm::vec3{0.34f});
            secondaryTemperatureKelvin = std::min(initialTemperatureKelvin + 110.0, std::max(720.0, safeAmbientKelvin));
        }
    }

    const bool isProjectileFragment = originRoll < projectileOriginProbability;
    double fragmentDensityDouble = speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter;
    double fragmentSpecificHeatDouble = speciesCatalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin;
    double fragmentEmissivityDouble = bolideSilicateRadiativeEmissivity;
    glm::vec3 fragmentAlbedo = targetZoneAlbedo;

    if (isProjectileFragment) {
        fragmentEmissivityDouble = static_cast<double>(meteoriteProfile.radiativeEmissivity);
        if (meteoriteProfile.meteoriteClass == BolideMeteoriteClass::IronNickel) {
            fragmentDensityDouble = speciesCatalog.metallicIronDensityKilogramsPerCubicMeter;
            fragmentSpecificHeatDouble = speciesCatalog.metallicIronSpecificHeatJoulesPerKilogramKelvin;
        } else if (meteoriteProfile.meteoriteClass == BolideMeteoriteClass::StonyIronPallasite) {
            fragmentDensityDouble = 0.5 * (speciesCatalog.metallicIronDensityKilogramsPerCubicMeter +
                                           speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter);
            fragmentSpecificHeatDouble = 0.5 * (speciesCatalog.metallicIronSpecificHeatJoulesPerKilogramKelvin +
                                                speciesCatalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin);
        }
        fragmentAlbedo = tintedMeteoriteAlbedo;
        secondaryAlbedo = darkGlassMeltAlbedo;
        const double projectileSecondaryCeilingKelvin =
            std::max(safeAmbientKelvin, std::max(2'350.0, safeAmbientKelvin + 450.0));
        secondaryTemperatureKelvin =
            std::clamp(initialTemperatureKelvin * 1.08 + 180.0, safeAmbientKelvin, projectileSecondaryCeilingKelvin);
    }

    return StratigraphicEjectaMaterial{
        .densityKilogramsPerCubicMeter = static_cast<float>(fragmentDensityDouble),
        .specificHeatJoulesPerKilogramKelvin = static_cast<float>(fragmentSpecificHeatDouble),
        .radiativeEmissivity = static_cast<float>(fragmentEmissivityDouble),
        .initialTemperatureKelvin = static_cast<float>(initialTemperatureKelvin),
        .matteAlbedoRgb = fragmentAlbedo,
        .secondaryMatteAlbedoRgb = secondaryAlbedo,
        .secondaryInitialTemperatureKelvin = static_cast<float>(secondaryTemperatureKelvin),
    };
}

struct EjectaLaunchCandidate {
    std::size_t originalIndex = 0U;
    glm::dvec3 launchWorldPositionMeters{0.0, 0.0, 0.0};
    double launchDelaySeconds = 0.0;
    double approximateFlightSeconds = 2.0;
    double rawVerticalSpeedMetersPerSecond = 8.0;
    std::int32_t initialBaseCellX = 0;
    std::int32_t initialBaseCellY = 0;
    float voxelEdgeMeters = 0.25f;
    StratigraphicEjectaMaterial material{};
    std::uint32_t materialSeed = 0U;
};

struct ScheduledDepositedCellHeight {
    double baseHeightMeters = 0.0;
    double addedHeightMeters = 0.0;
    bool hasBaseHeight = false;
};

} // namespace

BallisticEjectaSpawnResult spawnBallisticEjectaVoxels(
    std::uint64_t planetSeed, const UpcomingBolideForecast& forecast, const ExactBolideTimestamp& launchTimestamp,
    const glm::dvec3& impactGroundWorldPositionMeters, double planetRadiusMeters,
    double surfaceGravityMetersPerSecondSquared, double ambientSurfaceTemperatureKelvin,
    const glm::vec3& targetMatteAlbedoRgb, const BolideSpeciesCatalog& speciesCatalog,
    const surfaceExplorer::SurfaceRelief& relief, std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxelsInOut,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* reliefSamplingOptions,
    std::vector<ActiveBallisticEjectaVoxel>* prunedEjectaOut) {
    const double safeRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
    const double safeGravity = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double rimRadiusMeters = std::max(static_cast<double>(forecast.predictedCrater.rimRadiusMeters), 4.0);
    const std::size_t desiredCount = std::clamp<std::size_t>(
        minimumBallisticEjectaSpawnCount +
            static_cast<std::size_t>(std::lround(ballisticEjectaCountPerProjectileDiameterMeter *
                                                 std::max(forecast.projectileDiameterMeters, 0.0))),
        minimumBallisticEjectaSpawnCount, maximumSingleImpactBallisticEjectaSpawnCount);
    std::size_t prunedExistingCount = 0U;
    if (ejectaVoxelsInOut.size() + desiredCount > maximumActiveBallisticEjectaVoxels) {
        const std::size_t excessCount = (ejectaVoxelsInOut.size() + desiredCount) - maximumActiveBallisticEjectaVoxels;
        std::size_t writeIndex = 0U;
        for (std::size_t readIndex = 0U; readIndex < ejectaVoxelsInOut.size(); ++readIndex) {
            auto& entry = ejectaVoxelsInOut[readIndex];
            if (prunedExistingCount < excessCount && !entry.pendingLiquidAbsorption) {
                if (prunedEjectaOut != nullptr) {
                    prunedEjectaOut->push_back(std::move(entry));
                }
                ++prunedExistingCount;
                continue;
            }
            if (writeIndex != readIndex) {
                ejectaVoxelsInOut[writeIndex] = std::move(entry);
            }
            ++writeIndex;
        }
        ejectaVoxelsInOut.resize(writeIndex);
    }
    const std::size_t firstSpawnedIndex = ejectaVoxelsInOut.size();

    const core::Vector3Double normalCore = core::normalizeVector(forecast.impactDirectionUnit);
    core::Vector3Double downrangeCore{};
    core::Vector3Double crossrangeCore{};
    computeImpactDownrangeAxes(normalCore, forecast.impactAzimuthRadians, downrangeCore, crossrangeCore);
    const glm::dvec3 normalUnit{normalCore.coordinateX, normalCore.coordinateY, normalCore.coordinateZ};
    const glm::dvec3 downrangeUnit{downrangeCore.coordinateX, downrangeCore.coordinateY, downrangeCore.coordinateZ};
    const glm::dvec3 crossrangeUnit{crossrangeCore.coordinateX, crossrangeCore.coordinateY, crossrangeCore.coordinateZ};

    const auto chartAnchor = resolvePlanetFixedVoxelGridAnchor(normalUnit, safeRadiusMeters);
    const glm::quat gridWorldOrientation =
        computeVoxelGridWorldOrientation(chartAnchor.east, chartAnchor.up, chartAnchor.south);
    const glm::dvec3 gravityAcceleration = -safeGravity * chartAnchor.up;

    const double semiMajorFactor = computeObliqueCraterSemiMajorFactor(
        forecast.impactAngleRadians, static_cast<double>(forecast.predictedCrater.complexityBlend));
    const double semiMajorMeters = rimRadiusMeters * semiMajorFactor;
    const double semiMinorMeters = rimRadiusMeters / semiMajorFactor;
    const double gravitySpeedScale = std::sqrt(safeGravity / 9.81);
    const double craterVelocityFactor = std::clamp(std::sqrt(rimRadiusMeters / 16.0), 0.72, 1.35);
    const double curtainExcavationDurationSeconds =
        std::clamp(computeMaxwellCraterExcavationDurationSeconds(rimRadiusMeters, safeGravity),
                   ejectaCurtainMinimumDelayDurationSeconds, ejectaCurtainMaximumDelayDurationSeconds);
    const double obliqueMomentumProgress =
        forecast.impactAngleRadians < obliqueEjectaThresholdRadians
            ? std::clamp((obliqueEjectaThresholdRadians - forecast.impactAngleRadians) / obliqueEjectaThresholdRadians,
                         0.0, 1.0)
            : 0.0;
    const double safeAmbientKelvin = std::max(ambientSurfaceTemperatureKelvin, 120.0);
    const double peakShockKelvin =
        std::max(forecast.predictedPeakShockFloorTemperatureKelvin, safeAmbientKelvin + 600.0);
    const double maximumRangeMeters =
        std::min(maximumBallisticEjectaDepositionRangeMeters, std::max(140.0, 12.0 * rimRadiusMeters));
    const double rangeSpeedCap = std::sqrt(safeGravity * maximumRangeMeters);
    const bool allowLargeBoulders = forecast.projectileDiameterMeters >= 1.2 || rimRadiusMeters >= 10.0;
    const bool allowOneMeterBoulders = forecast.projectileDiameterMeters >= 1.5 || rimRadiusMeters >= 12.0;
    constexpr double degreesToRadians = std::numbers::pi / 180.0;

    const BolideMeteoriteProfile meteoriteProfile =
        describeBolideMeteoriteProfile(resolveEffectiveBolideMeteoriteClass(forecast));
    std::uint64_t hashState = advanceDeterministicImpactHash(planetSeed ^ forecast.eventIdentifier ^ 0xE7EC7A001ULL);
    std::vector<EjectaLaunchCandidate> candidates;
    candidates.reserve(desiredCount);

    for (std::size_t voxelIndex = 0U; voxelIndex < desiredCount; ++voxelIndex) {
        hashState = advanceDeterministicImpactHash(hashState);
        const double uniformRadius = hashToUnitOpenClosedDouble(hashState);
        const double normalizedLaunchRadius = 0.04 + 0.90 * std::pow(uniformRadius, 0.58);
        const double launchDelaySeconds =
            curtainExcavationDurationSeconds *
            std::pow(std::clamp(normalizedLaunchRadius, 0.0, 1.0), ejectaCurtainLaunchDelayExponent);
        const double azimuthFromDownrange = sampleObliqueEjectaAzimuthRadians(forecast.impactAngleRadians, hashState);

        const double cosineAzimuth = std::cos(azimuthFromDownrange);
        const double sineAzimuth = std::sin(azimuthFromDownrange);
        const double downrangeOffsetMeters = normalizedLaunchRadius * semiMajorMeters * cosineAzimuth;
        const double crossrangeOffsetMeters = normalizedLaunchRadius * semiMinorMeters * sineAzimuth;
        const glm::dvec3 radialOutwardTangent =
            glm::normalize(downrangeUnit * cosineAzimuth + crossrangeUnit * sineAzimuth);

        hashState = advanceDeterministicImpactHash(hashState);
        const double sizeRoll = hashToUnitOpenClosedDouble(hashState);
        const double quantizedEdgeMeters = selectZoneQuantizedVoxelEdgeMeters(
            normalizedLaunchRadius, sizeRoll, allowLargeBoulders, allowOneMeterBoulders);
        const float voxelEdgeMeters = static_cast<float>(quantizedEdgeMeters);
        const int spanCells = std::clamp<int>(
            static_cast<int>(std::lround(static_cast<double>(voxelEdgeMeters) * depositedVoxelCellsPerMeter)), 1, 4);

        hashState = advanceDeterministicImpactHash(hashState);
        const double speedJitter = 0.80 + 0.40 * hashToUnitOpenClosedDouble(hashState);
        const double softenedRadialFactor = (0.45 + 0.94) / (0.45 + normalizedLaunchRadius);
        const double obliqueSpeedModulation = 1.0 + 0.22 * obliqueMomentumProgress * cosineAzimuth;

        double rawLaunchSpeedMetersPerSecond = 0.0;
        double sizeMinimumSpeedMetersPerSecond = ejectaMinimumLaunchSpeedMetersPerSecond * gravitySpeedScale;
        double sizeMaximumSpeedMetersPerSecond = ejectaMaximumLaunchSpeedMetersPerSecond * gravitySpeedScale;
        if (spanCells == 1) {
            rawLaunchSpeedMetersPerSecond = 8.8 * craterVelocityFactor * gravitySpeedScale *
                                            std::pow(softenedRadialFactor, 1.48) * speedJitter * obliqueSpeedModulation;
            sizeMinimumSpeedMetersPerSecond = (normalizedLaunchRadius < 0.40 ? 18.0 : 8.5) * gravitySpeedScale;
            sizeMaximumSpeedMetersPerSecond = ejectaMaximumLaunchSpeedMetersPerSecond * gravitySpeedScale;
        } else if (spanCells == 2) {
            rawLaunchSpeedMetersPerSecond = 7.4 * craterVelocityFactor * gravitySpeedScale *
                                            std::pow(softenedRadialFactor, 1.05) * speedJitter * obliqueSpeedModulation;
            sizeMinimumSpeedMetersPerSecond = 9.0 * gravitySpeedScale;
            sizeMaximumSpeedMetersPerSecond = 24.0 * gravitySpeedScale;
        } else if (spanCells == 3) {
            rawLaunchSpeedMetersPerSecond = 6.2 * craterVelocityFactor * gravitySpeedScale *
                                            std::pow(softenedRadialFactor, 0.92) * speedJitter * obliqueSpeedModulation;
            sizeMinimumSpeedMetersPerSecond = 7.5 * gravitySpeedScale;
            sizeMaximumSpeedMetersPerSecond = 19.5 * gravitySpeedScale;
        } else {
            rawLaunchSpeedMetersPerSecond = 5.4 * craterVelocityFactor * gravitySpeedScale *
                                            std::pow(softenedRadialFactor, 0.85) * speedJitter * obliqueSpeedModulation;
            sizeMinimumSpeedMetersPerSecond = ejectaMinimumLaunchSpeedMetersPerSecond * gravitySpeedScale;
            sizeMaximumSpeedMetersPerSecond = 16.0 * gravitySpeedScale;
        }
        const double effectiveMaximumSpeedMetersPerSecond =
            std::max(sizeMinimumSpeedMetersPerSecond + 2.0, std::min(sizeMaximumSpeedMetersPerSecond, rangeSpeedCap));
        const double launchSpeedMetersPerSecond = applySmoothBallisticSpeedCeiling(
            rawLaunchSpeedMetersPerSecond, sizeMinimumSpeedMetersPerSecond, effectiveMaximumSpeedMetersPerSecond);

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
            const double centerElevationDegrees = 54.0 + 9.0 * innerCoreBlend;
            const double spreadDegrees = 20.0 + 2.0 * innerCoreBlend;
            const double fineDegrees = centerElevationDegrees + (elevationRoll - 0.5) * spreadDegrees;
            elevationAngleRadians = std::clamp(fineDegrees * degreesToRadians + obliqueForwardTiltRadians,
                                               42.0 * degreesToRadians, 76.0 * degreesToRadians);
        }

        const double horizontalSpeed = launchSpeedMetersPerSecond * std::cos(elevationAngleRadians);
        const double verticalSpeed = launchSpeedMetersPerSecond * std::sin(elevationAngleRadians);
        const double approximateFlightSeconds =
            std::clamp((2.0 * verticalSpeed) / safeGravity, minimumBallisticEjectaFlightDurationSeconds,
                       maximumBallisticEjectaFlightDurationSeconds);

        const StratigraphicEjectaMaterial material =
            resolveStratigraphicEjectaMaterial(normalizedLaunchRadius, safeAmbientKelvin, peakShockKelvin,
                                               targetMatteAlbedoRgb, speciesCatalog, meteoriteProfile, hashState);

        hashState = advanceDeterministicImpactHash(hashState);
        const glm::dvec3 launchWorldPosition = impactGroundWorldPositionMeters + downrangeUnit * downrangeOffsetMeters +
                                               crossrangeUnit * crossrangeOffsetMeters +
                                               normalUnit * (0.5 * static_cast<double>(voxelEdgeMeters) + 0.35);
        const glm::dvec3 approximateLandingWorld =
            launchWorldPosition + radialOutwardTangent * (horizontalSpeed * approximateFlightSeconds);
        const glm::dvec3 approximateLandingUnit = glm::normalize(approximateLandingWorld);
        glm::dvec2 landingChartMeters{0.0, 0.0};
        if (!projectDirectionToPatchChartMeters(chartAnchor.east, chartAnchor.up, chartAnchor.south,
                                                approximateLandingUnit, safeRadiusMeters, landingChartMeters)) {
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

    std::ranges::sort(candidates, [](const EjectaLaunchCandidate& left, const EjectaLaunchCandidate& right) noexcept {
        const double leftArrivalSeconds = left.launchDelaySeconds + left.approximateFlightSeconds;
        const double rightArrivalSeconds = right.launchDelaySeconds + right.approximateFlightSeconds;
        if (leftArrivalSeconds != rightArrivalSeconds) {
            return leftArrivalSeconds < rightArrivalSeconds;
        }
        return left.originalIndex < right.originalIndex;
    });

    std::unordered_map<std::uint64_t, ScheduledDepositedCellHeight> scheduledCellHeights;
    scheduledCellHeights.reserve(candidates.size() * 6U);

    for (const auto& existing : ejectaVoxelsInOut) {
        if (glm::dot(existing.chartUpUnit, chartAnchor.up) <= 0.999999999 ||
            glm::dot(existing.chartEastUnit, chartAnchor.east) <= 0.999999999) {
            continue;
        }
        const std::uint8_t existingSpan = std::clamp<std::uint8_t>(existing.targetSpanCells, 1U, 4U);
        for (std::uint8_t offsetY = 0U; offsetY < existingSpan; ++offsetY) {
            for (std::uint8_t offsetX = 0U; offsetX < existingSpan; ++offsetX) {
                const float delta =
                    existing.targetCellAddedHeightMeters[static_cast<std::size_t>(offsetY) * existingSpan + offsetX];
                if (delta > 0.0f) {
                    const std::uint64_t key =
                        packDepositedVoxelCoordinateKey(existing.targetBaseCellX + static_cast<std::int32_t>(offsetX),
                                                        existing.targetBaseCellY + static_cast<std::int32_t>(offsetY));
                    scheduledCellHeights[key].addedHeightMeters += static_cast<double>(delta);
                }
            }
        }
    }

    std::uint32_t terrainHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto readScheduledCellTopHeightMeters = [&](std::int32_t cellX, std::int32_t cellY) -> double {
        const std::uint64_t cellKey = packDepositedVoxelCoordinateKey(cellX, cellY);
        auto& entry = scheduledCellHeights[cellKey];
        if (!entry.hasBaseHeight) {
            const glm::dvec2 cellCenterMeters = computeDepositedVoxelFootprintCenterMeters(cellX, cellY, 1U);
            const glm::dvec3 cellDirection = computeChartPointUnitDirection(
                chartAnchor.east, chartAnchor.up, chartAnchor.south, cellCenterMeters, safeRadiusMeters);
            const auto sample = surfaceExplorer::sampleSurfaceReliefWithHint(relief, cellDirection, terrainHint,
                                                                             nullptr, reliefSamplingOptions);
            entry.baseHeightMeters = surfaceExplorer::surfaceVoxelColumnElevationMeters(sample.column);
            entry.hasBaseHeight = true;
        }
        return entry.baseHeightMeters + entry.addedHeightMeters;
    };

    const auto evaluateFootprintHeightBounds = [&](std::int32_t baseCellX, std::int32_t baseCellY, int spanCells,
                                                   double& minimumHeightOut, double& maximumHeightOut) {
        minimumHeightOut = 1.0e9;
        maximumHeightOut = -1.0e9;
        for (int offsetY = 0; offsetY < spanCells; ++offsetY) {
            for (int offsetX = 0; offsetX < spanCells; ++offsetX) {
                const double cellHeight = readScheduledCellTopHeightMeters(baseCellX + offsetX, baseCellY + offsetY);
                minimumHeightOut = std::min(minimumHeightOut, cellHeight);
                maximumHeightOut = std::max(maximumHeightOut, cellHeight);
            }
        }
    };

    const auto stepDownBoulderSpanForFootprintRelief = [&](std::int32_t baseCellX, std::int32_t baseCellY,
                                                           int& spanCellsInOut, float& voxelEdgeMetersInOut,
                                                           double& minimumHeightOut, double& maximumHeightOut) {
        evaluateFootprintHeightBounds(baseCellX, baseCellY, spanCellsInOut, minimumHeightOut, maximumHeightOut);
        while (spanCellsInOut > 1 &&
               (maximumHeightOut - minimumHeightOut) > 1.5 * static_cast<double>(voxelEdgeMetersInOut) + 1.0e-6) {
            --spanCellsInOut;
            voxelEdgeMetersInOut =
                static_cast<float>(static_cast<double>(spanCellsInOut) * depositedVoxelCellSizeMeters);
            evaluateFootprintHeightBounds(baseCellX, baseCellY, spanCellsInOut, minimumHeightOut, maximumHeightOut);
        }
    };

    constexpr std::array<glm::ivec2, 4U> orthogonalOffsets{{{1, 0}, {-1, 0}, {0, 1}, {0, -1}}};
    ejectaVoxelsInOut.reserve(ejectaVoxelsInOut.size() + candidates.size());

    for (const auto& candidate : candidates) {
        std::int32_t baseCellX = candidate.initialBaseCellX;
        std::int32_t baseCellY = candidate.initialBaseCellY;
        float voxelEdgeMeters = candidate.voxelEdgeMeters;
        int spanCells = std::clamp<int>(
            static_cast<int>(std::lround(static_cast<double>(voxelEdgeMeters) * depositedVoxelCellsPerMeter)), 1, 4);

        double minimumFootprintHeight = 0.0;
        double maximumFootprintHeight = 0.0;
        stepDownBoulderSpanForFootprintRelief(baseCellX, baseCellY, spanCells, voxelEdgeMeters, minimumFootprintHeight,
                                              maximumFootprintHeight);

        // Dry granular angle-of-repose talus roll (<= 4 steepest-descent orthogonal steps) eliminating 1-voxel needles.
        for (int reposeStep = 0; reposeStep < maximumEjectaGranularReposeSteps; ++reposeStep) {
            double centerMinimumHeight = 0.0;
            double centerMaximumHeight = 0.0;
            evaluateFootprintHeightBounds(baseCellX, baseCellY, spanCells, centerMinimumHeight, centerMaximumHeight);
            const double proposedTopHeight = centerMaximumHeight + static_cast<double>(voxelEdgeMeters);
            const double reposeStepAllowanceMeters = localBolideVoxelMinimumEdgeMeters;
            double lowestNeighborHeight = centerMaximumHeight;
            glm::ivec2 bestNeighbor{baseCellX, baseCellY};
            const std::size_t directionStart = (candidate.originalIndex + static_cast<std::size_t>(reposeStep)) & 3U;
            for (std::size_t slot = 0U; slot < 4U; ++slot) {
                const glm::ivec2 offset = orthogonalOffsets[(directionStart + slot) & 3U] * spanCells;
                double neighborMinimumHeight = 0.0;
                double neighborMaximumHeight = 0.0;
                evaluateFootprintHeightBounds(baseCellX + offset.x, baseCellY + offset.y, spanCells,
                                              neighborMinimumHeight, neighborMaximumHeight);
                if (neighborMaximumHeight < lowestNeighborHeight - 1.0e-6) {
                    lowestNeighborHeight = neighborMaximumHeight;
                    bestNeighbor = {baseCellX + offset.x, baseCellY + offset.y};
                }
            }
            if (proposedTopHeight > lowestNeighborHeight + reposeStepAllowanceMeters + 1.0e-6 &&
                bestNeighbor != glm::ivec2{baseCellX, baseCellY}) {
                baseCellX = bestNeighbor.x;
                baseCellY = bestNeighbor.y;
            } else {
                break;
            }
        }

        stepDownBoulderSpanForFootprintRelief(baseCellX, baseCellY, spanCells, voxelEdgeMeters, minimumFootprintHeight,
                                              maximumFootprintHeight);

        const double targetBaseElevationMeters = maximumFootprintHeight;
        const double targetTopElevationMeters = targetBaseElevationMeters + static_cast<double>(voxelEdgeMeters);
        const double cellAreaSquareMeters = depositedVoxelCellSizeMeters * depositedVoxelCellSizeMeters;
        double physicalVolumeCubicMeters = 0.0;
        std::array<float, 16U> targetCellDeltas{};
        for (int offsetY = 0; offsetY < spanCells; ++offsetY) {
            for (int offsetX = 0; offsetX < spanCells; ++offsetX) {
                const std::int32_t cellX = baseCellX + offsetX;
                const std::int32_t cellY = baseCellY + offsetY;
                const double existingTop = readScheduledCellTopHeightMeters(cellX, cellY);
                const double quantizedDelta =
                    std::max(localBolideVoxelMinimumEdgeMeters,
                             std::round((targetTopElevationMeters - existingTop) * depositedVoxelCellsPerMeter) *
                                 depositedVoxelCellSizeMeters);
                const float storedDeltaMeters = static_cast<float>(quantizedDelta);
                targetCellDeltas[static_cast<std::size_t>(offsetY * spanCells + offsetX)] = storedDeltaMeters;
                physicalVolumeCubicMeters += static_cast<double>(storedDeltaMeters) * cellAreaSquareMeters;
                scheduledCellHeights[packDepositedVoxelCoordinateKey(cellX, cellY)].addedHeightMeters += quantizedDelta;
            }
        }

        const glm::dvec2 targetChartCenter =
            computeDepositedVoxelFootprintCenterMeters(baseCellX, baseCellY, static_cast<std::uint8_t>(spanCells));
        const glm::dvec3 targetUnitDirection = computeChartPointUnitDirection(
            chartAnchor.east, chartAnchor.up, chartAnchor.south, targetChartCenter, safeRadiusMeters);
        const glm::dvec3 targetWorldPositionMeters =
            targetUnitDirection *
            (safeRadiusMeters + targetBaseElevationMeters + 0.5 * static_cast<double>(voxelEdgeMeters));

        const glm::dvec3 displacementMeters = targetWorldPositionMeters - candidate.launchWorldPositionMeters;
        const double verticalDisplacementMeters = glm::dot(displacementMeters, chartAnchor.up);
        const double minimumVerticalSpeed =
            std::sqrt(2.0 * safeGravity * std::max(verticalDisplacementMeters, 0.0) + 12.0);
        const double effectiveVerticalSpeed = std::max(candidate.rawVerticalSpeedMetersPerSecond, minimumVerticalSpeed);
        const double discriminant = std::max(
            effectiveVerticalSpeed * effectiveVerticalSpeed - 2.0 * safeGravity * verticalDisplacementMeters, 0.0);
        const double flightDurationSeconds =
            std::clamp((effectiveVerticalSpeed + std::sqrt(discriminant)) / safeGravity,
                       minimumBallisticEjectaFlightDurationSeconds, maximumBallisticEjectaFlightDurationSeconds);
        const glm::dvec3 exactLaunchVelocity =
            displacementMeters / flightDurationSeconds - 0.5 * gravityAcceleration * flightDurationSeconds;

        const double coolingCoefficient = computeEjectaRadiativeCoolingCoefficient(
            voxelEdgeMeters, candidate.material.radiativeEmissivity, candidate.material.densityKilogramsPerCubicMeter,
            candidate.material.specificHeatJoulesPerKilogramKelvin, flightDurationSeconds);
        const ExactBolideTimestamp fragmentLaunchTimestamp =
            advanceBolideTimestamp(launchTimestamp, candidate.launchDelaySeconds);

        ejectaVoxelsInOut.push_back(ActiveBallisticEjectaVoxel{
            .launchTimestamp = fragmentLaunchTimestamp,
            .sourceImpactTimestamp = forecast.impactTimestamp,
            .launchWorldPositionMeters = candidate.launchWorldPositionMeters,
            .launchVelocityWorldMetersPerSecond = exactLaunchVelocity,
            .gravityAccelerationWorldMetersPerSecondSquared = gravityAcceleration,
            .targetWorldPositionMeters = targetWorldPositionMeters,
            .worldPositionMeters = candidate.launchWorldPositionMeters,
            .worldVelocityMetersPerSecond = exactLaunchVelocity,
            .chartUpUnit = chartAnchor.up,
            .chartEastUnit = chartAnchor.east,
            .chartSouthUnit = chartAnchor.south,
            .voxelGridOrientation = gridWorldOrientation,
            .spinAxisUnit = {0.0f, 1.0f, 0.0f},
            .spinAngleRadians = 0.0f,
            .spinRateRadiansPerSecond = 0.0f,
            .voxelEdgeMeters = voxelEdgeMeters,
            .densityKilogramsPerCubicMeter = candidate.material.densityKilogramsPerCubicMeter,
            .specificHeatJoulesPerKilogramKelvin = candidate.material.specificHeatJoulesPerKilogramKelvin,
            .radiativeEmissivity = candidate.material.radiativeEmissivity,
            .initialTemperatureKelvin = candidate.material.initialTemperatureKelvin,
            .temperatureKelvin = candidate.material.initialTemperatureKelvin,
            .ambientTemperatureKelvin = static_cast<float>(safeAmbientKelvin),
            .radiativeCoolingRateCoefficient = coolingCoefficient,
            .matteAlbedoRgb = candidate.material.matteAlbedoRgb,
            .launchDelaySeconds = candidate.launchDelaySeconds,
            .ageSeconds = -candidate.launchDelaySeconds,
            .flightDurationSeconds = flightDurationSeconds,
            .maximumLifetimeSeconds = flightDurationSeconds,
            .targetBaseCellX = baseCellX,
            .targetBaseCellY = baseCellY,
            .targetSpanCells = static_cast<std::uint8_t>(spanCells),
            .targetCellAddedHeightMeters = targetCellDeltas,
            .physicalVolumeCubicMeters = physicalVolumeCubicMeters,
            .materialSeed = candidate.materialSeed,
            .bounceCount = 0U,
            .secondaryMatteAlbedoRgb = candidate.material.secondaryMatteAlbedoRgb,
            .secondaryInitialTemperatureKelvin = candidate.material.secondaryInitialTemperatureKelvin,
            .secondaryTemperatureKelvin = candidate.material.secondaryInitialTemperatureKelvin,
            .settled = false,
            .isMacroStreamEvent = forecast.isMacroStreamEvent,
        });
    }
    return BallisticEjectaSpawnResult{
        .firstSpawnedIndex = firstSpawnedIndex,
        .spawnedCount = ejectaVoxelsInOut.size() - firstSpawnedIndex,
        .prunedExistingCount = prunedExistingCount,
    };
}

} // namespace derivean::engine::surfaceBolides
