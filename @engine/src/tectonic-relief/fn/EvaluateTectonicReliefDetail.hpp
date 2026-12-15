#pragma once

#include "tectonic-relief/constant/TectonicReliefConstants.hpp"
#include "tectonic-relief/fn/EvaluateFaultLandforms.hpp"
#include "tectonic-relief/fn/EvaluateVolcanicEdifice.hpp"
#include "tectonic-relief/schema/PlanetaryTectonicRelief.hpp"
#include "tectonic-relief/schema/TectonicReliefSample.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::tectonicRelief {

// Evaluates O(1), zero-allocation, C^1-continuous single-boundary tectonic fault relief and persistent
// volume-conserving volcanic edifices strictly from cached Delaunay triangle-edge and vertex descriptors.
// Zero procedural noise and zero periodic corrugation.
[[nodiscard]] inline TectonicReliefSample evaluateTectonicReliefDetail(
    const PlanetaryTectonicRelief& relief, const glm::dvec3& surfaceDirection, std::uint32_t triangleIndex,
    const std::array<std::uint32_t, 3>& vertexCellIndices) noexcept {
    TectonicReliefSample sample{};
    if (!relief.hasActiveRelief) {
        return sample;
    }

    const bool hasActiveTriangleEdges =
        triangleIndex < relief.triangleHasActiveEdges.size() && relief.triangleHasActiveEdges[triangleIndex] != 0U;
    const std::size_t columnCount = relief.columns.size();
    const bool hasAnyTriangleVolcanoes = relief.hasVolcanoes && vertexCellIndices[0] < columnCount &&
                                         vertexCellIndices[1] < columnCount && vertexCellIndices[2] < columnCount &&
                                         (relief.columns[vertexCellIndices[0]].volcanicEdificeHeightMeters > 1.0 ||
                                          relief.columns[vertexCellIndices[1]].volcanicEdificeHeightMeters > 1.0 ||
                                          relief.columns[vertexCellIndices[2]].volcanicEdificeHeightMeters > 1.0);

    if (!hasActiveTriangleEdges && !hasAnyTriangleVolcanoes) {
        return sample;
    }

    double totalElevationOffsetMeters = 0.0;
    double totalAlbedoContrast = 0.0;

    // 1. Evaluate up to 3 real Voronoi fault edges bounding this Delaunay triangle and merge connected arcs cleanly.
    if (hasActiveTriangleEdges && triangleIndex < relief.triangleEdgeIndices.size()) {
        const auto& edgeIndices = relief.triangleEdgeIndices[triangleIndex];
        std::array<EdgeLandformEvaluation, 3> evaluations{};
        std::array<double, 3> alongCoordinates{0.0, 0.0, 0.0};
        std::array<double, 3> crossCoordinates{0.0, 0.0, 0.0};
        std::array<const TectonicEdgeDescriptor*, 3> descriptors{nullptr, nullptr, nullptr};

        double activitySum = 0.0;
        double complementaryProduct = 1.0;
        double elevationSum = 0.0;
        double contrastSum = 0.0;

        for (std::size_t slot = 0U; slot < 3U; ++slot) {
            const std::uint32_t edgeIndex = edgeIndices[slot];
            if (edgeIndex >= relief.edges.size()) {
                continue;
            }
            const auto& descriptor = relief.edges[edgeIndex];
            if (!(descriptor.ridgeAmplitudeMeters > 1.0)) {
                continue;
            }
            descriptors[slot] = &descriptor;
            const glm::dvec3 relativeMeters = (surfaceDirection - descriptor.midpointUnit) * relief.planetRadiusMeters;
            alongCoordinates[slot] = glm::dot(relativeMeters, descriptor.tangentUnit);
            crossCoordinates[slot] = glm::dot(relativeMeters, descriptor.normalUnit);
            evaluations[slot] = evaluateSingleEdgeLandform(descriptor, alongCoordinates[slot], crossCoordinates[slot]);
            const double activity = evaluations[slot].activityWeight;
            if (activity > 0.0) {
                activitySum += activity;
                complementaryProduct *= (1.0 - activity);
                elevationSum += evaluations[slot].elevationOffsetMeters;
                contrastSum += evaluations[slot].albedoContrastFactor;
            }
        }

        if (activitySum > 1.0e-12) {
            const double unionMask = 1.0 - complementaryProduct;
            const double blendScale = unionMask / activitySum;
            totalElevationOffsetMeters += blendScale * elevationSum;
            totalAlbedoContrast += 0.65 * blendScale * contrastSum;
        }

        // Apply 100% anchored 3D Anderson thrust overhang strictly on an isolated active thrust front scarp.
        if (relief.hasThrustOverhangs) {
            for (std::size_t slot = 0U; slot < 3U; ++slot) {
                const auto* descriptor = descriptors[slot];
                if (descriptor == nullptr || !(descriptor->thrustOverhangWidthMeters > 0.0)) {
                    continue;
                }
                const double otherActivitySum = activitySum - evaluations[slot].activityWeight;
                const double junctionClearance = evaluateSmoothstepUnit((0.05 - otherActivitySum) / 0.05);
                if (junctionClearance > 0.0) {
                    applyAnchoredThrustOverhang(*descriptor, alongCoordinates[slot], crossCoordinates[slot],
                                                junctionClearance, totalElevationOffsetMeters, sample.hasOverhang,
                                                sample.overhangFloorOffsetMeters, sample.overhangCeilingOffsetMeters);
                    if (sample.hasOverhang) {
                        break;
                    }
                }
            }
        }
    }

    // 2. Compactly supported volume-conserving volcanic edifices anchored strictly at recorded vent coordinates.
    float maximumScoriaDarkening = 0.0f;
    float maximumVentTemperatureKelvin = 0.0f;
    if (hasAnyTriangleVolcanoes) {
        for (std::size_t slot = 0U; slot < 3U; ++slot) {
            const auto& descriptor = relief.columns[vertexCellIndices[slot]];
            if (!(descriptor.volcanicEdificeHeightMeters > 1.0)) {
                continue;
            }
            const VolcanicEvaluation volcano =
                evaluateVolcanicEdifice(descriptor, surfaceDirection, relief.planetRadiusMeters);
            if (volcano.elevationOffsetMeters != 0.0) {
                totalElevationOffsetMeters += volcano.elevationOffsetMeters;
                if (volcano.scoriaDarkeningWeight > 0.05f) {
                    sample.hasOverhang = false;
                } else if (sample.hasOverhang) {
                    sample.overhangFloorOffsetMeters += volcano.elevationOffsetMeters;
                    sample.overhangCeilingOffsetMeters += volcano.elevationOffsetMeters;
                }
            }
            maximumScoriaDarkening = std::max(maximumScoriaDarkening, volcano.scoriaDarkeningWeight);
            maximumVentTemperatureKelvin =
                std::max(maximumVentTemperatureKelvin, volcano.volcanicVentTemperatureKelvin);
        }
    }

    sample.elevationOffsetMeters = totalElevationOffsetMeters;
    sample.volcanicVentTemperatureKelvin = maximumVentTemperatureKelvin;

    // Strictly matte geological albedo modulation (darker basaltic troughs/scoria vs lighter dusty silicate crests).
    const float clampedContrast = static_cast<float>(std::clamp(totalAlbedoContrast, -1.0, 1.0));
    const float ridgeTint = 1.0f + 0.17f * clampedContrast;
    const float scoriaFactor = 1.0f - 0.28f * std::clamp(maximumScoriaDarkening, 0.0f, 1.0f);
    sample.matteAlbedoScale = glm::vec3{
        ridgeTint * scoriaFactor * (1.0f + 0.02f * clampedContrast),
        ridgeTint * scoriaFactor,
        ridgeTint * scoriaFactor * (1.0f - 0.02f * clampedContrast),
    };
    return sample;
}

} // namespace derivean::engine::tectonicRelief
