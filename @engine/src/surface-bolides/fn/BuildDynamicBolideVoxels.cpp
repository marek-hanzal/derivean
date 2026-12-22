// Cohesive dynamic bolide voxel & crater edit builder (530 lines): generates irregular 3D bolide clusters,
// persistent crater records with meteorite-class albedo/emissivity profiles, and non-rotating grid-aligned GPU
// instances including blazing progressively tapered incoming wake trails and deterministic composite-voxel flying
// ballistic ejecta boulders.
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/ClassifyBolideMeteorite.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <array>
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

void appendIncomingBolideWakeVoxelInstances(const ActiveIncomingBolide& bolide,
                                            const glm::dvec3& observerWorldPositionMeters, double leadTimeSeconds,
                                            double preProjectionVisualScale, double maximumProjectedDistanceMeters,
                                            const glm::quat& bodyOrientation,
                                            std::vector<DynamicSurfaceVoxelInstance>& instancesOut) {
    // Strictly zero incandescent plasma wake in vacuum or above the sensible atmospheric ablation layer.
    if (!(bolide.atmosphericPressureScale > 0.0) || !(bolide.surfaceTemperatureKelvin > 550.0)) {
        return;
    }
    const double impactSpeedMetersPerSecond = glm::length(bolide.impactVelocityWorldMetersPerSecond);
    if (!(impactSpeedMetersPerSecond > 1.0e-3)) {
        return;
    }

    const double clampedAtmosphericPressureScale = std::clamp(bolide.atmosphericPressureScale, 0.0, 2.0);
    const double atmosphericPresenceScale = std::clamp(bolide.atmosphericPressureScale / 0.01, 0.0, 1.0);
    const double ablationIntensity =
        evaluateCubicSmoothstep(550.0, 1'400.0, bolide.surfaceTemperatureKelvin) * atmosphericPresenceScale;
    if (!(ablationIntensity > 1.0e-3)) {
        return;
    }

    const glm::dvec3 trailDirectionUnit = -bolide.impactVelocityWorldMetersPerSecond / impactSpeedMetersPerSecond;
    const glm::dvec3 referenceAxis =
        std::abs(trailDirectionUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 trailTangentFirst = glm::normalize(glm::cross(referenceAxis, trailDirectionUnit));
    const glm::dvec3 trailTangentSecond = glm::cross(trailDirectionUnit, trailTangentFirst);
    const glm::dvec3 impactNormalUnit = glm::normalize(glm::dvec3{bolide.forecast.impactDirectionUnit.coordinateX,
                                                                  bolide.forecast.impactDirectionUnit.coordinateY,
                                                                  bolide.forecast.impactDirectionUnit.coordinateZ});

    const double pressureLengthFactor = (1.0 + 0.65 * clampedAtmosphericPressureScale) * ablationIntensity;
    const double wakeDurationSeconds = (0.24 + 0.26 * clampedAtmosphericPressureScale) * ablationIntensity;

    const double headDiameterMeters =
        std::max(bolide.forecast.projectileDiameterMeters, localBolideMinimumDiameterMeters);
    double headVoxelEdgeMeters = quantizeBolideClusterVoxelEdgeMeters(headDiameterMeters / 4.2);
    for (const auto& clusterVoxel : bolide.clusterVoxels) {
        headVoxelEdgeMeters = std::max(headVoxelEdgeMeters, static_cast<double>(clusterVoxel.voxelEdgeMeters));
    }

    const double scaledHeadDiameterMeters = headDiameterMeters * preProjectionVisualScale;
    const double scaledHeadRadiusMeters = 0.5 * scaledHeadDiameterMeters;
    const double scaledHeadVoxelEdgeMeters = headVoxelEdgeMeters * preProjectionVisualScale;
    const double nearSheathSpanMeters = 14.0 * scaledHeadDiameterMeters * pressureLengthFactor;
    const double physicalVelocitySpanMeters = std::min(impactSpeedMetersPerSecond * wakeDurationSeconds,
                                                       45.0 * scaledHeadDiameterMeters * pressureLengthFactor);
    const double extraVelocityTailMeters = std::max(0.0, physicalVelocitySpanMeters - nearSheathSpanMeters);

    const double pressureHeatBoostKelvin = (200.0 + 180.0 * clampedAtmosphericPressureScale) * ablationIntensity;
    const double wakeHeadFloorKelvin = bolide.surfaceTemperatureKelvin;
    const double wakeHeadCeilingKelvin = std::max(wakeHeadFloorKelvin, 2'750.0);
    const double wakeHeadTemperatureKelvin = std::clamp(bolide.surfaceTemperatureKelvin + pressureHeatBoostKelvin,
                                                        wakeHeadFloorKelvin, wakeHeadCeilingKelvin);
    const double wakeTailTemperatureKelvin = std::min(
        wakeHeadTemperatureKelvin, 520.0 + (220.0 + 140.0 * clampedAtmosphericPressureScale) * ablationIntensity);
    const double clampedLeadTimeSeconds = std::max(leadTimeSeconds, 0.0);
    const std::size_t activeWakeVoxelCount = std::clamp<std::size_t>(
        static_cast<std::size_t>(std::lround(static_cast<double>(incomingBolideWakeVoxelCount) * ablationIntensity)),
        2U, incomingBolideWakeVoxelCount);

    for (std::size_t wakeSlotIndex = 0U; wakeSlotIndex < activeWakeVoxelCount; ++wakeSlotIndex) {
        const double wakeFraction = static_cast<double>(wakeSlotIndex) / static_cast<double>(activeWakeVoxelCount - 1U);
        const double wakeDistanceMeters = 0.55 * scaledHeadDiameterMeters +
                                          nearSheathSpanMeters * std::pow(wakeFraction, 1.55) +
                                          extraVelocityTailMeters * (wakeFraction * wakeFraction * wakeFraction);

        const double edgeScaleFactor = 0.70 - 0.52 * std::pow(wakeFraction, 0.85);
        const double rawWakeVoxelEdgeMeters = std::max(scaledHeadVoxelEdgeMeters * edgeScaleFactor, 0.05);

        std::uint64_t slotHash = advanceDeterministicImpactHash(
            bolide.forecast.eventIdentifier ^ (static_cast<std::uint64_t>(wakeSlotIndex + 1U) * 0x9E3779B97F4A7C15ULL) ^
            0xA24BAED4963EE407ULL);
        const double baseAngleRadians = 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(slotHash);
        slotHash = advanceDeterministicImpactHash(slotHash);
        const double radialWeight = 0.45 + 0.55 * hashToUnitOpenClosedDouble(slotHash);
        const double flowPhaseRadians =
            baseAngleRadians + clampedLeadTimeSeconds * (3.2 + 1.4 * wakeFraction) + wakeFraction * 4.5;
        // Expanding transverse plume spread (~0.15-0.45 * visualHeadRadius) keeps the fiery wake unmistakable even
        // when viewed nearly head-on from ground zero while staying tightly collimated along -velocityDirection.
        const double plumeSpreadRadiusMeters =
            scaledHeadRadiusMeters * (0.15 + 0.30 * std::pow(wakeFraction, 0.85)) * radialWeight;
        const glm::dvec3 perpendicularOffsetMeters =
            (trailTangentFirst * std::cos(flowPhaseRadians) + trailTangentSecond * std::sin(flowPhaseRadians)) *
            plumeSpreadRadiusMeters;

        glm::dvec3 wakeWorldPositionMeters =
            bolide.currentWorldPositionMeters + trailDirectionUnit * wakeDistanceMeters + perpendicularOffsetMeters;
        const double heightAboveImpactGroundMeters =
            glm::dot(wakeWorldPositionMeters - bolide.impactGroundWorldPositionMeters, impactNormalUnit);
        const double minimumGroundClearanceMeters = 0.5 * rawWakeVoxelEdgeMeters;
        if (heightAboveImpactGroundMeters < minimumGroundClearanceMeters) {
            wakeWorldPositionMeters +=
                impactNormalUnit * (minimumGroundClearanceMeters - heightAboveImpactGroundMeters);
        }

        const glm::dvec3 observerToWake = wakeWorldPositionMeters - observerWorldPositionMeters;
        const double wakeObserverDistanceMeters = glm::length(observerToWake);
        double renderedWakeEdgeMeters = rawWakeVoxelEdgeMeters;
        if (wakeObserverDistanceMeters > maximumProjectedDistanceMeters && wakeObserverDistanceMeters > 1.0) {
            const double wakeProjectionRatio = maximumProjectedDistanceMeters / wakeObserverDistanceMeters;
            wakeWorldPositionMeters = observerWorldPositionMeters + observerToWake * wakeProjectionRatio;
            renderedWakeEdgeMeters *= wakeProjectionRatio;
        }

        const double wakeTemperatureKelvin =
            wakeHeadTemperatureKelvin -
            (wakeHeadTemperatureKelvin - wakeTailTemperatureKelvin) * std::pow(wakeFraction, 0.78);
        const glm::vec3 wakeMatteAlbedoRgb = glm::mix(bolide.voxelMatteAlbedoRgb, glm::vec3{0.08f, 0.07f, 0.065f},
                                                      static_cast<float>(0.35 + 0.55 * wakeFraction));

        instancesOut.push_back(DynamicSurfaceVoxelInstance{
            .worldPositionMeters = wakeWorldPositionMeters,
            .worldOrientation = bodyOrientation,
            .voxelEdgeMeters = static_cast<float>(renderedWakeEdgeMeters),
            .matteAlbedoRgb = wakeMatteAlbedoRgb,
            .temperatureKelvin = static_cast<float>(wakeTemperatureKelvin),
            .materialSeed = static_cast<std::uint32_t>(slotHash & 0xFFFFFFFFULL),
        });
    }
}

struct CompositeBoulderChildCell {
    std::int8_t minimumCellX = 0;
    std::int8_t minimumCellY = 0;
    std::int8_t minimumCellZ = 0;
    std::uint8_t edgeCellCount = 1U;
};

struct CompositeBoulderTemplate {
    std::uint8_t childCount = 0U;
    std::array<CompositeBoulderChildCell, 6U> children{};
};

// Non-overlapping face-adjacent fractured rock templates on the 0.25 m lattice (zero heap allocation).
constexpr std::array<CompositeBoulderTemplate, 6U> mediumCompositeBoulderTemplates{{
    // L-shaped fractured corner (3 x 0.25 m)
    {3U, {{{0, 0, 0, 1U}, {1, 0, 0, 1U}, {0, 1, 0, 1U}}}},
    // 3D jagged corner shard (4 x 0.25 m)
    {4U, {{{0, 0, 0, 1U}, {1, 0, 0, 1U}, {0, 1, 0, 1U}, {0, 0, 1, 1U}}}},
    // Stepped diagonal slab (4 x 0.25 m)
    {4U, {{{0, 0, 0, 1U}, {1, 0, 0, 1U}, {0, 0, 1, 1U}, {1, 1, 0, 1U}}}},
    // Chipped block missing three corners (5 x 0.25 m)
    {5U, {{{0, 0, 0, 1U}, {1, 0, 0, 1U}, {0, 0, 1, 1U}, {1, 0, 1, 1U}, {0, 1, 0, 1U}}}},
    // Split wedge ridge (5 x 0.25 m)
    {5U, {{{0, 0, 0, 1U}, {1, 0, 0, 1U}, {0, 1, 0, 1U}, {1, 1, 0, 1U}, {0, 0, 1, 1U}}}},
    // Flat fractured splinter (2 x 0.25 m)
    {2U, {{{0, 0, 0, 1U}, {1, 0, 0, 1U}}}},
}};

constexpr std::array<CompositeBoulderTemplate, 4U> largeCompositeBoulderTemplates{{
    // 0.50 m core + 4 x 0.25 m jagged shoulders (5 children)
    {5U, {{{0, 0, 0, 2U}, {2, 0, 0, 1U}, {2, 0, 1, 1U}, {0, 2, 0, 1U}, {1, 1, 2, 1U}}}},
    // 0.50 m core + 3 x 0.25 m orthogonal fracture ledges (4 children)
    {4U, {{{0, 0, 0, 2U}, {2, 0, 1, 1U}, {1, 2, 0, 1U}, {0, 0, 2, 1U}}}},
    // 0.50 m core + 5 x 0.25 m chipped slab flanges (6 children)
    {6U, {{{0, 0, 0, 2U}, {2, 0, 0, 1U}, {2, 1, 0, 1U}, {0, 0, 2, 1U}, {1, 0, 2, 1U}, {0, 2, 1, 1U}}}},
    // 0.50 m core + 4 x 0.25 m stepped diagonal crag (5 children)
    {5U, {{{0, 0, 0, 2U}, {2, 1, 0, 1U}, {1, 2, 1, 1U}, {0, 1, 2, 1U}, {2, 0, 1, 1U}}}},
}};

constexpr std::array<CompositeBoulderTemplate, 4U> monolithicCompositeBoulderTemplates{{
    // Twin/triple L-monolith (3 x 0.50 m + 2 x 0.25 m chips = 5 children)
    {5U, {{{0, 0, 0, 2U}, {2, 0, 0, 2U}, {0, 2, 0, 2U}, {2, 2, 0, 1U}, {1, 0, 2, 1U}}}},
    // Stepped 3D corner boulder (3 x 0.50 m + 3 x 0.25 m crown shards = 6 children)
    {6U, {{{0, 0, 0, 2U}, {2, 0, 0, 2U}, {0, 0, 2, 2U}, {0, 2, 0, 1U}, {1, 2, 0, 1U}, {2, 0, 2, 1U}}}},
    // Offset jagged crag (2 x 0.50 m + 3 x 0.25 m shoulders = 5 children)
    {5U, {{{0, 0, 0, 2U}, {1, 2, 0, 2U}, {2, 0, 0, 1U}, {2, 0, 1, 1U}, {0, 1, 2, 1U}}}},
    // Chipped stepped megablock (3 x 0.50 m + 3 x 0.25 m facets = 6 children)
    {6U, {{{0, 0, 0, 2U}, {2, 0, 0, 2U}, {0, 2, 1, 2U}, {0, 0, 2, 1U}, {2, 2, 0, 1U}, {1, 0, 2, 1U}}}},
}};

[[nodiscard]] glm::vec3 applyGridAlignedOctahedralSymmetry(const glm::vec3& localOffset,
                                                           std::uint64_t symmetryBits) noexcept {
    constexpr std::array<std::array<int, 3U>, 6U> axisPermutations{{
        {0, 1, 2},
        {0, 2, 1},
        {1, 0, 2},
        {1, 2, 0},
        {2, 0, 1},
        {2, 1, 0},
    }};
    const auto& permutation = axisPermutations[static_cast<std::size_t>(symmetryBits % 6U)];
    const std::uint64_t signBits = symmetryBits / 6U;
    const float signX = (signBits & 1U) != 0U ? -1.0f : 1.0f;
    const float signY = (signBits & 2U) != 0U ? -1.0f : 1.0f;
    const float signZ = (signBits & 4U) != 0U ? -1.0f : 1.0f;
    return {
        localOffset[permutation[0U]] * signX,
        localOffset[permutation[1U]] * signY,
        localOffset[permutation[2U]] * signZ,
    };
}

void appendCompositeBoulderVoxelInstances(const ActiveBallisticEjectaVoxel& ejecta,
                                          std::vector<DynamicSurfaceVoxelInstance>& instancesOut) {
    const std::uint64_t baseSeedHash =
        advanceDeterministicImpactHash(static_cast<std::uint64_t>(ejecta.materialSeed) ^ 0xC0517EB001DEULL);
    const CompositeBoulderTemplate* selectedTemplate = nullptr;
    if (ejecta.voxelEdgeMeters >= 0.90f) {
        selectedTemplate = &monolithicCompositeBoulderTemplates[static_cast<std::size_t>(
            baseSeedHash % monolithicCompositeBoulderTemplates.size())];
    } else if (ejecta.voxelEdgeMeters >= 0.70f) {
        selectedTemplate = &largeCompositeBoulderTemplates[static_cast<std::size_t>(
            baseSeedHash % largeCompositeBoulderTemplates.size())];
    } else {
        selectedTemplate = &mediumCompositeBoulderTemplates[static_cast<std::size_t>(
            baseSeedHash % mediumCompositeBoulderTemplates.size())];
    }

    const std::size_t childCount = static_cast<std::size_t>(selectedTemplate->childCount);
    glm::vec3 weightedCentroidCells{0.0f, 0.0f, 0.0f};
    float totalWeight = 0.0f;
    for (std::size_t childIndex = 0U; childIndex < childCount; ++childIndex) {
        const auto& child = selectedTemplate->children[childIndex];
        const float edgeCells = static_cast<float>(child.edgeCellCount);
        const float childVolumeWeight = edgeCells * edgeCells * edgeCells;
        const glm::vec3 childCenterCells{
            static_cast<float>(child.minimumCellX) + 0.5f * edgeCells,
            static_cast<float>(child.minimumCellY) + 0.5f * edgeCells,
            static_cast<float>(child.minimumCellZ) + 0.5f * edgeCells,
        };
        weightedCentroidCells += childCenterCells * childVolumeWeight;
        totalWeight += childVolumeWeight;
    }
    const glm::vec3 centroidCells = totalWeight > 0.0f ? (weightedCentroidCells / totalWeight) : glm::vec3{0.0f};
    const std::uint64_t symmetryBits = advanceDeterministicImpactHash(baseSeedHash ^ 0x9E3779B97F4A7C15ULL);
    const bool hasSecondaryMaterial =
        glm::dot(ejecta.secondaryMatteAlbedoRgb, ejecta.secondaryMatteAlbedoRgb) > 1.0e-6f;
    const float childGridUnitMeters = static_cast<float>(localBolideVoxelMinimumEdgeMeters);

    for (std::size_t childIndex = 0U; childIndex < childCount; ++childIndex) {
        const auto& child = selectedTemplate->children[childIndex];
        const float edgeCells = static_cast<float>(child.edgeCellCount);
        const glm::vec3 centeredCells{
            static_cast<float>(child.minimumCellX) + 0.5f * edgeCells - centroidCells.x,
            static_cast<float>(child.minimumCellY) + 0.5f * edgeCells - centroidCells.y,
            static_cast<float>(child.minimumCellZ) + 0.5f * edgeCells - centroidCells.z,
        };
        const glm::vec3 orientedLocalOffsetMeters =
            applyGridAlignedOctahedralSymmetry(centeredCells, symmetryBits) * childGridUnitMeters;
        const glm::dvec3 worldOffsetMeters = glm::dvec3(ejecta.voxelGridOrientation * orientedLocalOffsetMeters);

        const std::uint64_t childHash =
            advanceDeterministicImpactHash(static_cast<std::uint64_t>(ejecta.materialSeed) ^
                                           (static_cast<std::uint64_t>(childIndex + 1U) * 0x9E3779B97F4A7C15ULL));
        const double materialRoll = hashToUnitOpenClosedDouble(childHash);
        const std::uint64_t tintHash = advanceDeterministicImpactHash(childHash);
        const double tintRoll = hashToUnitOpenClosedDouble(tintHash);

        glm::vec3 childAlbedoRgb = ejecta.matteAlbedoRgb;
        float childTemperatureKelvin = ejecta.temperatureKelvin;
        if (childIndex == 0U) {
            const float coreGrainScale = static_cast<float>(0.96 + 0.08 * tintRoll);
            childAlbedoRgb = glm::clamp(ejecta.matteAlbedoRgb * coreGrainScale, glm::vec3{0.028f}, glm::vec3{0.48f});
        } else if (hasSecondaryMaterial && (childIndex + 1U == childCount || materialRoll < 0.42)) {
            const float secondaryGrainScale = static_cast<float>(0.92 + 0.16 * tintRoll);
            childAlbedoRgb =
                glm::clamp(ejecta.secondaryMatteAlbedoRgb * secondaryGrainScale, glm::vec3{0.028f}, glm::vec3{0.48f});
            if (ejecta.secondaryTemperatureKelvin > 0.0f) {
                childTemperatureKelvin = ejecta.secondaryTemperatureKelvin;
            }
        } else {
            const float fractureFaceScale = static_cast<float>(0.80 + 0.34 * tintRoll);
            childAlbedoRgb = glm::clamp(ejecta.matteAlbedoRgb * fractureFaceScale, glm::vec3{0.028f}, glm::vec3{0.48f});
            const float edgeThermalFactor = static_cast<float>(0.92 + 0.16 * materialRoll);
            const float minimumEdgeTemperatureKelvin = std::max(ejecta.ambientTemperatureKelvin, 0.0f);
            const float maximumEdgeTemperatureKelvin =
                std::max({minimumEdgeTemperatureKelvin, ejecta.temperatureKelvin, 2'350.0f});
            childTemperatureKelvin = std::clamp(ejecta.temperatureKelvin * edgeThermalFactor,
                                                minimumEdgeTemperatureKelvin, maximumEdgeTemperatureKelvin);
        }

        instancesOut.push_back(DynamicSurfaceVoxelInstance{
            .worldPositionMeters = ejecta.worldPositionMeters + worldOffsetMeters,
            .worldOrientation = ejecta.voxelGridOrientation,
            .voxelEdgeMeters = edgeCells * childGridUnitMeters,
            .matteAlbedoRgb = childAlbedoRgb,
            .temperatureKelvin = childTemperatureKelvin,
            .materialSeed = static_cast<std::uint32_t>(childHash & 0xFFFFFFFFULL),
        });
    }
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
                                                           const BolideSpeciesCatalog& speciesCatalog,
                                                           double surfaceGravityMetersPerSecondSquared) noexcept {
    const double clampedGravityMetersPerSecondSquared = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const PreparedObliqueCraterGeometry preparedGeometry =
        prepareObliqueCraterGeometry(forecast.predictedCrater, clampedGravityMetersPerSecondSquared);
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
    // Physical radiative-conductive chill-crust skin thickness d = 2 * sqrt(kappa * t_ref) (Turcotte & Schubert 2014)
    // modulated gently by crater floor melt depth; exact k = eps * sigma / (rho * c_p * d) for dT/dt = -k(T^4 -
    // T_amb^4).
    const double conductiveChillSkinMeters = 2.0 * std::sqrt(silicateThermalDiffusivitySquareMetersPerSecond * 600.0);
    const double meltLayerFloorAreaMetersSquared =
        std::numbers::pi * std::max(0.25 * rimRadiusMeters * rimRadiusMeters, 1.0);
    const double averageMeltDepthMeters =
        forecast.predictedImpactMeltVolumeCubicMeters / meltLayerFloorAreaMetersSquared;
    const double effectiveRadiatingCrustMeters =
        std::clamp(std::max(conductiveChillSkinMeters, std::min(averageMeltDepthMeters, 0.08)), 0.015, 0.08);
    const double coolingRateCoefficient =
        (emissivity * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) /
        (std::max(floorDensity, 1000.0) * std::max(floorSpecificHeat, 300.0) * effectiveRadiatingCrustMeters);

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

        // Project distant approaching bolides safely inside 0.80 * farPlaneMeters along the exact sky ray while
        // preserving exact angular diameter so space approaches are never far-plane clipped.
        double visualScale = preProjectionVisualScale;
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

        appendIncomingBolideWakeVoxelInstances(bolide, observerWorldPositionMeters, leadTimeSeconds,
                                               preProjectionVisualScale, maximumProjectedDistanceMeters,
                                               bodyOrientation, instancesOut);
    }

    for (const auto& ejecta : system.ejectaVoxels) {
        if (ejecta.settled || ejecta.pendingLiquidAbsorption || ejecta.ageSeconds < 0.0 ||
            bolideTimestampDifferenceSeconds(system.currentTimestamp, ejecta.launchTimestamp) < 0.0) {
            continue;
        }
        if (ejecta.voxelEdgeMeters >= 0.50f - 1.0e-4f) {
            appendCompositeBoulderVoxelInstances(ejecta, instancesOut);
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
