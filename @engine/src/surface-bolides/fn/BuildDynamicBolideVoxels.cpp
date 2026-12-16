#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceBolides {
namespace {

using namespace simulation::crustalImpacts;

[[nodiscard]] double quantizeBolideClusterVoxelEdgeMeters(double rawEdgeMeters) noexcept {
    const double steps = std::max(1.0, std::ceil(rawEdgeMeters / localBolideVoxelMinimumEdgeMeters));
    return steps * localBolideVoxelMinimumEdgeMeters;
}

} // namespace

std::vector<BolideClusterVoxelOffset> buildBolideClusterVoxels(std::uint64_t seed, double projectileDiameterMeters) {
    const double safeDiameter = std::max(projectileDiameterMeters, localBolideMinimumDiameterMeters);
    const double voxelEdgeMeters = quantizeBolideClusterVoxelEdgeMeters(safeDiameter / 4.2);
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

void collectDynamicSurfaceVoxelInstances(const LiveSurfaceBolideSystem& system,
                                         const glm::dvec3& observerWorldPositionMeters,
                                         std::vector<DynamicSurfaceVoxelInstance>& instancesOut) {
    instancesOut.clear();
    instancesOut.reserve(system.ejectaVoxels.size() + system.incomingBolides.size() * 32U);

    const double farPlaneMeters = 4.0 * static_cast<double>(surfaceExplorer::outerSurfaceChartExtentMeters);
    const double maximumProjectedDistanceMeters = 0.80 * farPlaneMeters;

    for (const auto& bolide : system.incomingBolides) {
        if (bolide.impacted) {
            continue;
        }
        const double leadTimeSeconds =
            bolideTimestampDifferenceSeconds(bolide.forecast.impactTimestamp, system.currentTimestamp);
        if (leadTimeSeconds < -0.05 || leadTimeSeconds > localBolideApproachVisibilitySeconds) {
            continue;
        }

        const glm::dvec3 observerToBolide = bolide.currentWorldPositionMeters - observerWorldPositionMeters;
        const double observerDistanceMeters = glm::length(observerToBolide);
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

        // Project distant approaching bolides safely inside 0.80 * farPlaneMeters along the exact sky ray while
        // preserving exact angular diameter so space approaches are never far-plane clipped.
        glm::dvec3 renderedCenterWorldMeters = bolide.currentWorldPositionMeters;
        if (observerDistanceMeters > maximumProjectedDistanceMeters && observerDistanceMeters > 1.0) {
            const double projectionRatio = maximumProjectedDistanceMeters / observerDistanceMeters;
            renderedCenterWorldMeters = observerWorldPositionMeters + observerToBolide * projectionRatio;
            visualScale *= projectionRatio;
        }

        // Strictly non-rotating orientation aligned with the planet-fixed local surface tangent voxel grid.
        const glm::quat bodyOrientation = bolide.voxelGridOrientation;
        for (const auto& clusterVoxel : bolide.clusterVoxels) {
            const glm::dvec3 scaledLocalOffset = glm::dvec3(clusterVoxel.localOffsetMeters) * visualScale;
            const glm::dvec3 gridAlignedOffset = glm::dvec3(bodyOrientation * glm::vec3(scaledLocalOffset));
            instancesOut.push_back(DynamicSurfaceVoxelInstance{
                .worldPositionMeters = renderedCenterWorldMeters + gridAlignedOffset,
                .worldOrientation = bodyOrientation,
                .voxelEdgeMeters = static_cast<float>(static_cast<double>(clusterVoxel.voxelEdgeMeters) * visualScale),
                .matteAlbedoRgb = bolide.voxelMatteAlbedoRgb,
                .temperatureKelvin = static_cast<float>(bolide.surfaceTemperatureKelvin),
                .materialSeed = clusterVoxel.materialSeed,
            });
        }
    }

    for (const auto& ejecta : system.ejectaVoxels) {
        if (ejecta.settled) {
            continue;
        }
        instancesOut.push_back(DynamicSurfaceVoxelInstance{
            .worldPositionMeters = ejecta.worldPositionMeters,
            .worldOrientation = ejecta.voxelGridOrientation,
            .voxelEdgeMeters = ejecta.voxelEdgeMeters,
            .matteAlbedoRgb = ejecta.matteAlbedoRgb,
            .temperatureKelvin = ejecta.temperatureKelvin,
            .materialSeed = ejecta.materialSeed,
        });
    }
}

} // namespace derivean::engine::surfaceBolides
