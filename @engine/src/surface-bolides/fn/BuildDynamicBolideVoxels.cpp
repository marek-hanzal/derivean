#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"

#include "ballistic-voxels/fn/EvaluateRadiativeVoxelCooling.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/ClassifyBolideMeteorite.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-bolides/fn/InternalDynamicBolideVoxels.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::surfaceBolides {
namespace {

[[nodiscard]] double evaluateIncomingBolideVisualScale(double observerDistanceMeters,
                                                       double projectileDiameterMeters) noexcept {
    if (!(observerDistanceMeters > 0.0)) {
        return 1.0;
    }
    const double logarithmicDistanceRange =
        std::log(localBolideApproachFarReferenceDistanceMeters / localBolideApproachNearReferenceDistanceMeters);
    const double distanceFraction =
        std::clamp(std::log(std::max(observerDistanceMeters, localBolideApproachNearReferenceDistanceMeters) /
                            localBolideApproachNearReferenceDistanceMeters) /
                       logarithmicDistanceRange,
                   0.0, 1.0);
    const double minimumAngularDiameterRadians =
        localBolideApproachFarMinimumAngularDiameterRadians *
        std::pow(localBolideApproachAngularGrowthRatio, 1.0 - distanceFraction);
    const double desiredDiameterMeters = observerDistanceMeters * minimumAngularDiameterRadians;
    return std::max(1.0, desiredDiameterMeters / std::max(projectileDiameterMeters, localBolideMinimumDiameterMeters));
}

} // namespace

PersistentBolideCraterEdit buildPersistentBolideCraterEdit(
    const UpcomingBolideForecast& forecast, double planetRadiusMeters, double ambientSurfaceTemperatureKelvin,
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    const double clampedGravityMetersPerSecondSquared = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const simulation::crustalImpacts::PreparedObliqueCraterGeometry preparedGeometry =
        simulation::crustalImpacts::prepareObliqueCraterGeometry(forecast.predictedCrater,
                                                                 clampedGravityMetersPerSecondSquared);
    const double safeRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
    const double outerRadiusMeters = preparedGeometry.outerBoundingRadiusMeters;
    const double angularExtentRadians = std::min((outerRadiusMeters * 1.06 + 4.0) / safeRadiusMeters, std::numbers::pi);
    const double rimRadiusMeters = std::max(preparedGeometry.rimRadiusMeters, 2.0);

    const BolideMeteoriteProfile meteoriteProfile =
        describeBolideMeteoriteProfile(resolveEffectiveBolideMeteoriteClass(forecast));
    const double floorDensity = speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter;
    const double floorSpecificHeat = speciesCatalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin;
    const double emissivity =
        0.75 * bolideSilicateRadiativeEmissivity + 0.25 * static_cast<double>(meteoriteProfile.radiativeEmissivity);
    // Physical radiative-conductive chill-crust skin thickness d = 2 * sqrt(kappa * t_ref) (Turcotte & Schubert 2014).
    const double conductiveChillSkinMeters = 2.0 * std::sqrt(silicateThermalDiffusivitySquareMetersPerSecond * 600.0);
    const double meltLayerFloorAreaMetersSquared =
        std::numbers::pi * std::max(0.25 * rimRadiusMeters * rimRadiusMeters, 1.0);
    const double averageMeltDepthMeters =
        forecast.predictedImpactMeltVolumeCubicMeters / meltLayerFloorAreaMetersSquared;
    const double effectiveRadiatingCrustMeters =
        std::clamp(std::max(conductiveChillSkinMeters, std::min(averageMeltDepthMeters, 0.08)), 0.015, 0.08);
    const double coolingRateCoefficient = ballisticVoxels::computeRadiativeCoolingRateCoefficient(
        emissivity, floorDensity, floorSpecificHeat, effectiveRadiatingCrustMeters);

    return PersistentBolideCraterEdit{
        .eventIdentifier = forecast.eventIdentifier,
        .impactTimestamp = forecast.impactTimestamp,
        .crater = forecast.predictedCrater,
        .preparedGeometry = preparedGeometry,
        .planetRadiusMeters = safeRadiusMeters,
        .surfaceGravityMetersPerSecondSquared = clampedGravityMetersPerSecondSquared,
        .outerBoundingRadiusMeters = outerRadiusMeters,
        .minimumNormalDot = std::cos(angularExtentRadians),
        .peakShockFloorTemperatureKelvin = forecast.predictedPeakShockFloorTemperatureKelvin,
        .ambientFloorTemperatureKelvin = std::max(ambientSurfaceTemperatureKelvin, 120.0),
        .radiativeCoolingRateCoefficient = coolingRateCoefficient,
        .impactMeltVolumeCubicMeters = forecast.predictedImpactMeltVolumeCubicMeters,
        .shockThermalEnergyJoules =
            forecast.predictedShockThermalEnergyJoules > 0.0
                ? forecast.predictedShockThermalEnergyJoules
                : (0.35 * forecast.kineticEnergyJoules *
                   (0.40 + 0.60 * std::clamp(std::sin(forecast.impactAngleRadians), 0.001, 1.0))),
        .excavationDurationSeconds =
            computeMaxwellCraterExcavationDurationSeconds(rimRadiusMeters, surfaceGravityMetersPerSecondSquared),
        .lastCommittedExcavationStep = 0,
        .isMetallicIron = forecast.isMetallicIron,
        .isMacroStreamEvent = forecast.isMacroStreamEvent,
    };
}

void collectDynamicSurfaceVoxelInstances(const LiveSurfaceBolideSystem& system,
                                         const glm::dvec3& observerWorldPositionMeters,
                                         std::vector<DynamicSurfaceVoxelInstance>& instancesOut) {
    instancesOut.clear();
    instancesOut.reserve(system.ejectaVoxels.size() * 3U +
                         system.incomingBolides.size() * (64U + incomingBolideWakeVoxelCount));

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
        const double preProjectionVisualScale =
            evaluateIncomingBolideVisualScale(observerDistanceMeters, bolide.forecast.projectileDiameterMeters);

        double visualScale = preProjectionVisualScale;
        glm::dvec3 renderedCenterWorldMeters = bolide.currentWorldPositionMeters;
        if (observerDistanceMeters > maximumProjectedDistanceMeters && observerDistanceMeters > 1.0) {
            const double projectionRatio = maximumProjectedDistanceMeters / observerDistanceMeters;
            renderedCenterWorldMeters = observerWorldPositionMeters + observerToBolide * projectionRatio;
            visualScale *= projectionRatio;
        }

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

        detail::appendIncomingBolideWakeVoxelInstances(bolide, observerWorldPositionMeters, leadTimeSeconds,
                                                       preProjectionVisualScale, maximumProjectedDistanceMeters,
                                                       bodyOrientation, instancesOut);
    }

    for (const auto& ejecta : system.ejectaVoxels) {
        if (ejecta.settled || ejecta.pendingLiquidAbsorption || ejecta.ageSeconds < 0.0 ||
            bolideTimestampDifferenceSeconds(system.currentTimestamp, ejecta.launchTimestamp) < 0.0) {
            continue;
        }
        if (ejecta.voxelEdgeMeters >= 0.50f - 1.0e-4f) {
            detail::appendCompositeBoulderVoxelInstances(ejecta, instancesOut);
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
