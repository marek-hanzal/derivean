// Cohesive ballistic ejecta launch & pre-targeted 0.25 m grid repose scheduler (~461 lines): samples Housen &
// Holsapple (2011) oblique ejecta velocities, resolves dry granular angle-of-repose talus targets in arrival order,
// and computes exact closed-form gravity parabolas with 0.000000 m landing snap and zero flight-time terrain queries.
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/ClassifyBolideMeteorite.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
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

struct EjectaLaunchCandidate {
    std::size_t originalIndex = 0U;
    glm::dvec3 launchWorldPositionMeters{0.0, 0.0, 0.0};
    double approximateFlightSeconds = 2.0;
    double rawVerticalSpeedMetersPerSecond = 8.0;
    std::int32_t initialBaseCellX = 0;
    std::int32_t initialBaseCellY = 0;
    float voxelEdgeMeters = 0.25f;
    float densityKilogramsPerCubicMeter = 2950.0f;
    float specificHeatJoulesPerKilogramKelvin = 1200.0f;
    float radiativeEmissivity = 0.90f;
    float initialTemperatureKelvin = 1600.0f;
    glm::vec3 matteAlbedoRgb{0.10f, 0.095f, 0.09f};
    std::uint32_t materialSeed = 0U;
};

} // namespace

void spawnBallisticEjectaVoxels(std::uint64_t planetSeed, const UpcomingBolideForecast& forecast,
                                const ExactBolideTimestamp& launchTimestamp,
                                const glm::dvec3& impactGroundWorldPositionMeters, double planetRadiusMeters,
                                double surfaceGravityMetersPerSecondSquared, double ambientSurfaceTemperatureKelvin,
                                const glm::vec3& targetMatteAlbedoRgb, const BolideSpeciesCatalog& speciesCatalog,
                                const surfaceExplorer::SurfaceRelief& relief,
                                std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxelsInOut,
                                const regionalCrustCascade::RegionalCascadeSamplingOptions* reliefSamplingOptions) {
    const double safeRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
    const double safeGravity = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double rimRadiusMeters = std::max(static_cast<double>(forecast.predictedCrater.rimRadiusMeters), 4.0);
    const std::size_t desiredCount =
        std::clamp<std::size_t>(220U + static_cast<std::size_t>(std::lround(60.0 * forecast.projectileDiameterMeters)),
                                220U, maximumActiveBallisticEjectaVoxels);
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

    const auto chartAnchor = resolvePlanetFixedVoxelGridAnchor(normalUnit, safeRadiusMeters);
    const glm::quat gridWorldOrientation =
        computeVoxelGridWorldOrientation(chartAnchor.east, chartAnchor.up, chartAnchor.south);
    const glm::dvec3 gravityAcceleration = -safeGravity * chartAnchor.up;

    const double semiMajorFactor = computeObliqueCraterSemiMajorFactor(
        forecast.impactAngleRadians, static_cast<double>(forecast.predictedCrater.complexityBlend));
    const double semiMajorMeters = rimRadiusMeters * semiMajorFactor;
    const double semiMinorMeters = rimRadiusMeters / semiMajorFactor;
    const double characteristicSpeedMetersPerSecond = std::sqrt(safeGravity * rimRadiusMeters);
    const double inverseCouplingExponent = 1.0 / ejectaCouplingExponentMu;
    const double safeAmbientKelvin = std::max(ambientSurfaceTemperatureKelvin, 120.0);
    const double peakShockKelvin =
        std::max(forecast.predictedPeakShockFloorTemperatureKelvin, safeAmbientKelvin + 600.0);
    const double maximumRangeMeters =
        std::min(maximumBallisticEjectaDepositionRangeMeters, std::max(140.0, 12.0 * rimRadiusMeters));

    const BolideMeteoriteProfile meteoriteProfile =
        describeBolideMeteoriteProfile(resolveEffectiveBolideMeteoriteClass(forecast));
    std::uint64_t hashState = advanceDeterministicImpactHash(planetSeed ^ forecast.eventIdentifier ^ 0xE7EC7A001ULL);
    std::vector<EjectaLaunchCandidate> candidates;
    candidates.reserve(desiredCount);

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
        const double rangeSpeedCap = std::sqrt(safeGravity * maximumRangeMeters);
        const double launchSpeedMetersPerSecond =
            std::clamp(rawLaunchSpeed, ejectaMinimumLaunchSpeedMetersPerSecond,
                       std::min(ejectaMaximumLaunchSpeedMetersPerSecond, rangeSpeedCap));

        hashState = advanceDeterministicImpactHash(hashState);
        const double baseElevationRadians = (45.0 / 180.0) * std::numbers::pi;
        const double obliqueForwardTilt =
            (forecast.impactAngleRadians < obliqueEjectaThresholdRadians && cosineAzimuth > 0.0) ? -0.14 * cosineAzimuth
                                                                                                 : 0.0;
        const double elevationAngleRadians =
            std::clamp(baseElevationRadians + obliqueForwardTilt + (hashToUnitOpenClosedDouble(hashState) - 0.5) * 0.44,
                       0.38, 1.24);

        const double horizontalSpeed = launchSpeedMetersPerSecond * std::cos(elevationAngleRadians);
        const double verticalSpeed = launchSpeedMetersPerSecond * std::sin(elevationAngleRadians);
        const double approximateFlightSeconds =
            std::clamp((2.0 * verticalSpeed) / safeGravity, minimumBallisticEjectaFlightDurationSeconds,
                       maximumBallisticEjectaFlightDurationSeconds);

        // Keep landed ejecta naturally low & blocky: mostly 0.25 m rubble slabs with occasional 0.50 m boulders.
        hashState = advanceDeterministicImpactHash(hashState);
        const double sizeRoll = hashToUnitOpenClosedDouble(hashState);
        double quantizedEdgeMeters = localBolideVoxelMinimumEdgeMeters;
        if (sizeRoll > 0.96 && forecast.projectileDiameterMeters >= 3.0 && normalizedLaunchRadius > 0.55) {
            quantizedEdgeMeters = 0.75;
        } else if (sizeRoll > 0.72) {
            quantizedEdgeMeters = 0.50;
        }
        const float voxelEdgeMeters = static_cast<float>(quantizedEdgeMeters);
        const int spanCells = std::clamp<int>(
            static_cast<int>(std::lround(static_cast<double>(voxelEdgeMeters) * depositedVoxelCellsPerMeter)), 1, 4);

        hashState = advanceDeterministicImpactHash(hashState);
        const double hotFraction = 1.0 - evaluateCubicSmoothstep(0.32, 0.94, normalizedLaunchRadius);
        const double temperatureJitter = 0.90 + 0.20 * hashToUnitOpenClosedDouble(hashState);
        const double initialTemperatureKelvin = std::clamp(
            safeAmbientKelvin + (peakShockKelvin - safeAmbientKelvin) * std::pow(hotFraction, 0.65) * temperatureJitter,
            safeAmbientKelvin, 2'350.0);

        // ~28% of ejecta fragments preserve distinct fallen extraterrestrial meteorite rock/metal, while ~72%
        // represent freshly exhumed local planetary crust boulders.
        hashState = advanceDeterministicImpactHash(hashState);
        const double originRoll = hashToUnitOpenClosedDouble(hashState);
        const double projectileOriginProbability = normalizedLaunchRadius < 0.55 ? 0.36 : 0.20;
        const bool isProjectileFragment = originRoll < projectileOriginProbability;
        hashState = advanceDeterministicImpactHash(hashState);
        const float lithologicTintScale = static_cast<float>(0.93 + 0.14 * hashToUnitOpenClosedDouble(hashState));

        double fragmentDensityDouble = speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter;
        double fragmentSpecificHeatDouble = speciesCatalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin;
        double fragmentEmissivityDouble = bolideSilicateRadiativeEmissivity;
        glm::vec3 fragmentAlbedo = glm::clamp(
            targetMatteAlbedoRgb * (static_cast<float>(0.70 + 0.34 * normalizedLaunchRadius) * lithologicTintScale),
            glm::vec3{0.055f}, glm::vec3{0.32f});
        if (isProjectileFragment) {
            fragmentEmissivityDouble = static_cast<double>(meteoriteProfile.radiativeEmissivity);
            if (meteoriteProfile.meteoriteClass == BolideMeteoriteClass::IronNickel) {
                fragmentDensityDouble = speciesCatalog.metallicIronDensityKilogramsPerCubicMeter;
                fragmentSpecificHeatDouble = speciesCatalog.metallicIronSpecificHeatJoulesPerKilogramKelvin;
            } else if (meteoriteProfile.meteoriteClass == BolideMeteoriteClass::StonyIronPallasite) {
                fragmentDensityDouble = 0.5 * (speciesCatalog.metallicIronDensityKilogramsPerCubicMeter +
                                               speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter);
                fragmentSpecificHeatDouble =
                    0.5 * (speciesCatalog.metallicIronSpecificHeatJoulesPerKilogramKelvin +
                           speciesCatalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin);
            }
            glm::vec3 baseMeteoriteAlbedo = meteoriteProfile.matteAlbedoRgb;
            if (meteoriteProfile.meteoriteClass == BolideMeteoriteClass::StonyIronPallasite) {
                const float ironMatrixWeight = static_cast<float>(originRoll / projectileOriginProbability) * 0.45f;
                baseMeteoriteAlbedo =
                    glm::mix(meteoriteProfile.matteAlbedoRgb, glm::vec3{0.19f, 0.21f, 0.24f}, ironMatrixWeight);
            }
            fragmentAlbedo = glm::clamp(baseMeteoriteAlbedo * lithologicTintScale, glm::vec3{0.028f}, glm::vec3{0.48f});
        }
        const float fragmentDensity = static_cast<float>(fragmentDensityDouble);
        const float fragmentSpecificHeat = static_cast<float>(fragmentSpecificHeatDouble);
        const float fragmentEmissivity = static_cast<float>(fragmentEmissivityDouble);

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
            .approximateFlightSeconds = approximateFlightSeconds,
            .rawVerticalSpeedMetersPerSecond = verticalSpeed,
            .initialBaseCellX = baseCellX,
            .initialBaseCellY = baseCellY,
            .voxelEdgeMeters = voxelEdgeMeters,
            .densityKilogramsPerCubicMeter = fragmentDensity,
            .specificHeatJoulesPerKilogramKelvin = fragmentSpecificHeat,
            .radiativeEmissivity = fragmentEmissivity,
            .initialTemperatureKelvin = static_cast<float>(initialTemperatureKelvin),
            .matteAlbedoRgb = fragmentAlbedo,
            .materialSeed = static_cast<std::uint32_t>(hashState & 0xFFFFFFFFULL),
        });
    }

    std::ranges::sort(candidates, [](const EjectaLaunchCandidate& left, const EjectaLaunchCandidate& right) noexcept {
        if (left.approximateFlightSeconds != right.approximateFlightSeconds) {
            return left.approximateFlightSeconds < right.approximateFlightSeconds;
        }
        return left.originalIndex < right.originalIndex;
    });

    std::unordered_map<std::uint64_t, double> baseGroundHeightCache;
    std::unordered_map<std::uint64_t, double> scheduledAddedHeight;
    baseGroundHeightCache.reserve(candidates.size() * 4U);
    scheduledAddedHeight.reserve(candidates.size() * 4U);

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
                    scheduledAddedHeight[key] += static_cast<double>(delta);
                }
            }
        }
    }

    std::uint32_t terrainHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto readScheduledCellTopHeightMeters = [&](std::int32_t cellX, std::int32_t cellY) -> double {
        const std::uint64_t cellKey = packDepositedVoxelCoordinateKey(cellX, cellY);
        double baseHeightMeters = 0.0;
        if (const auto found = baseGroundHeightCache.find(cellKey); found != baseGroundHeightCache.end()) {
            baseHeightMeters = found->second;
        } else {
            const glm::dvec2 cellCenterMeters = computeDepositedVoxelFootprintCenterMeters(cellX, cellY, 1U);
            const glm::dvec3 cellDirection = computeChartPointUnitDirection(
                chartAnchor.east, chartAnchor.up, chartAnchor.south, cellCenterMeters, safeRadiusMeters);
            const auto sample = surfaceExplorer::sampleSurfaceReliefWithHint(relief, cellDirection, terrainHint,
                                                                             nullptr, reliefSamplingOptions);
            baseHeightMeters = surfaceExplorer::surfaceVoxelColumnElevationMeters(sample.column);
            baseGroundHeightCache.emplace(cellKey, baseHeightMeters);
        }
        const auto addedFound = scheduledAddedHeight.find(cellKey);
        return baseHeightMeters + (addedFound != scheduledAddedHeight.end() ? addedFound->second : 0.0);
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
        evaluateFootprintHeightBounds(baseCellX, baseCellY, spanCells, minimumFootprintHeight, maximumFootprintHeight);
        if (spanCells > 1 && (maximumFootprintHeight - minimumFootprintHeight) > 0.75 + 1.0e-6) {
            spanCells = 1;
            voxelEdgeMeters = static_cast<float>(localBolideVoxelMinimumEdgeMeters);
        }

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

        evaluateFootprintHeightBounds(baseCellX, baseCellY, spanCells, minimumFootprintHeight, maximumFootprintHeight);
        if (spanCells > 1 && (maximumFootprintHeight - minimumFootprintHeight) > 0.75 + 1.0e-6) {
            spanCells = 1;
            voxelEdgeMeters = static_cast<float>(localBolideVoxelMinimumEdgeMeters);
            evaluateFootprintHeightBounds(baseCellX, baseCellY, spanCells, minimumFootprintHeight,
                                          maximumFootprintHeight);
        }

        const double targetBaseElevationMeters = maximumFootprintHeight;
        const double targetTopElevationMeters = targetBaseElevationMeters + static_cast<double>(voxelEdgeMeters);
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
                targetCellDeltas[static_cast<std::size_t>(offsetY * spanCells + offsetX)] =
                    static_cast<float>(quantizedDelta);
                scheduledAddedHeight[packDepositedVoxelCoordinateKey(cellX, cellY)] += quantizedDelta;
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
            voxelEdgeMeters, candidate.radiativeEmissivity, candidate.densityKilogramsPerCubicMeter,
            candidate.specificHeatJoulesPerKilogramKelvin, flightDurationSeconds);

        ejectaVoxelsInOut.push_back(ActiveBallisticEjectaVoxel{
            .launchTimestamp = launchTimestamp,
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
            .densityKilogramsPerCubicMeter = candidate.densityKilogramsPerCubicMeter,
            .specificHeatJoulesPerKilogramKelvin = candidate.specificHeatJoulesPerKilogramKelvin,
            .radiativeEmissivity = candidate.radiativeEmissivity,
            .initialTemperatureKelvin = candidate.initialTemperatureKelvin,
            .temperatureKelvin = candidate.initialTemperatureKelvin,
            .ambientTemperatureKelvin = static_cast<float>(safeAmbientKelvin),
            .radiativeCoolingRateCoefficient = coolingCoefficient,
            .matteAlbedoRgb = candidate.matteAlbedoRgb,
            .ageSeconds = 0.0,
            .flightDurationSeconds = flightDurationSeconds,
            .maximumLifetimeSeconds = flightDurationSeconds,
            .targetBaseCellX = baseCellX,
            .targetBaseCellY = baseCellY,
            .targetSpanCells = static_cast<std::uint8_t>(spanCells),
            .targetCellAddedHeightMeters = targetCellDeltas,
            .materialSeed = candidate.materialSeed,
            .bounceCount = 0U,
            .settled = false,
        });
    }
}

} // namespace derivean::engine::surfaceBolides
