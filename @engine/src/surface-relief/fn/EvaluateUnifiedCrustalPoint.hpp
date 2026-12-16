#pragma once

#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/fn/EvaluateDryHillslopeRelief.hpp"
#include "surface-relief/fn/ExtractSingleCrustalCellRelief.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct UnifiedCrustalPointEvaluation {
    double elevationMeters = 0.0;
    glm::vec3 matteAlbedoRgb{0.14f, 0.125f, 0.105f};
    StratigraphicColumnSample stratigraphy{};
};

// SINGLE AUTHORITATIVE TERRAIN ELEVATION & STRATIGRAPHY EVALUATOR shared identically by 3D chunk baking, GPU
// shadow/AO/GI clipmap, Jolt player collision, explorer grounding, local fluid bed, and Atlas POIs (0.000000 m unity).
[[nodiscard]] inline UnifiedCrustalPointEvaluation evaluateUnifiedCrustalSurfacePoint(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, const std::array<double, 3U>& vertexElevationsMeters,
    const std::array<double, 3U>& vertexDamages, const std::array<double, 3U>& vertexHorizonElevationsMeters,
    const std::array<double, 3U>& vertexSlopeMagnitudes,
    const std::array<CellStratigraphySummary, 3U>& vertexStratigraphy, const std::array<double, 3U>& barycentricWeights,
    double characteristicCellSpacingMeters, bool hasPlasticDamage, bool hasStratigraphy, float surfaceTemperatureKelvin,
    const glm::vec3& fallbackMatteAlbedoRgb, const simulation::crustalImpacts::ImpactCraterCatalog* impactCatalog,
    const simulation::crustalImpacts::ImpactCraterSpatialIndex* impactSpatialIndex) noexcept {
    UnifiedCrustalPointEvaluation result{};
    const double firstWeight = barycentricWeights[0];
    const double secondWeight = barycentricWeights[1];
    const double thirdWeight = barycentricWeights[2];

    double interpolatedDamage = 0.0;
    const double baseElevationMeters =
        hasPlasticDamage
            ? evaluateContinuousEscarpmentElevation(vertexElevationsMeters, vertexDamages, barycentricWeights,
                                                    characteristicCellSpacingMeters, &interpolatedDamage)
            : (firstWeight * vertexElevationsMeters[0] + secondWeight * vertexElevationsMeters[1] +
               thirdWeight * vertexElevationsMeters[2]);

    simulation::crustalImpacts::ImpactCraterSample impactSample{};
    if (impactCatalog != nullptr && impactSpatialIndex != nullptr && impactSpatialIndex->hasAnyActiveCraters) {
        impactSample = simulation::crustalImpacts::evaluateImpactCraterCatalogAtDirection(
            surfaceGrid, *impactCatalog, *impactSpatialIndex, unitDirection, nearestCellIndex);
    }

    const double elevationWithCratersMeters = baseElevationMeters + impactSample.elevationDeltaMeters;
    const double tectonicSlopeMagnitude = firstWeight * vertexSlopeMagnitudes[0] +
                                          secondWeight * vertexSlopeMagnitudes[1] +
                                          thirdWeight * vertexSlopeMagnitudes[2];
    const double craterSlopeSquared = impactSample.tangentGradientX * impactSample.tangentGradientX +
                                      impactSample.tangentGradientY * impactSample.tangentGradientY +
                                      impactSample.tangentGradientZ * impactSample.tangentGradientZ;
    const double continuousSlopeMagnitude =
        std::sqrt(tectonicSlopeMagnitude * tectonicSlopeMagnitude + craterSlopeSquared);

    if (!hasStratigraphy) {
        result.elevationMeters = elevationWithCratersMeters;
        const float combinedDamage = static_cast<float>(
            std::clamp(interpolatedDamage + impactSample.brecciaDamageBoost * (1.0 - interpolatedDamage), 0.0, 1.0));
        result.matteAlbedoRgb =
            (impactSample.brecciaDamageBoost > 0.0)
                ? modulateStratumMatteAlbedoRgb(fallbackMatteAlbedoRgb, combinedDamage, surfaceTemperatureKelvin)
                : fallbackMatteAlbedoRgb;
        return result;
    }

    const double horizonElevationMeters = firstWeight * vertexHorizonElevationsMeters[0] +
                                          secondWeight * vertexHorizonElevationsMeters[1] +
                                          thirdWeight * vertexHorizonElevationsMeters[2];
    const float firstWeightFloat = static_cast<float>(firstWeight);
    const float secondWeightFloat = static_cast<float>(secondWeight);
    const float thirdWeightFloat = static_cast<float>(thirdWeight);

    std::array<float, 3U> thicknesses{};
    for (std::size_t layerSlot = 0U; layerSlot < 3U; ++layerSlot) {
        thicknesses[layerSlot] = firstWeightFloat * vertexStratigraphy[0].upperLayerThicknessesMeters[layerSlot] +
                                 secondWeightFloat * vertexStratigraphy[1].upperLayerThicknessesMeters[layerSlot] +
                                 thirdWeightFloat * vertexStratigraphy[2].upperLayerThicknessesMeters[layerSlot];
    }
    std::array<float, surfaceStratigraphyLayerCount> competences{};
    for (std::size_t bandSlot = 0U; bandSlot < surfaceStratigraphyLayerCount; ++bandSlot) {
        competences[bandSlot] = firstWeightFloat * vertexStratigraphy[0].layerCompetence[bandSlot] +
                                secondWeightFloat * vertexStratigraphy[1].layerCompetence[bandSlot] +
                                thirdWeightFloat * vertexStratigraphy[2].layerCompetence[bandSlot];
    }

    const DryHillslopeReliefResult hillslope = evaluateDryHillslopeAndStratigraphicRelief(
        elevationWithCratersMeters, horizonElevationMeters, thicknesses, competences, interpolatedDamage,
        continuousSlopeMagnitude, impactSample.wallTalusFraction);
    result.elevationMeters = elevationWithCratersMeters + hillslope.elevationDeltaMeters;

    const float combinedDamageFloat = static_cast<float>(
        std::clamp(interpolatedDamage + (1.0 - interpolatedDamage) * std::max(impactSample.brecciaDamageBoost,
                                                                              0.45 * hillslope.talusScreeFraction),
                   0.0, 1.0));

    std::array<glm::vec3, surfaceStratigraphyLayerCount> modulatedBands{};
    for (std::size_t bandSlot = 0U; bandSlot < surfaceStratigraphyLayerCount; ++bandSlot) {
        const glm::vec3 mineralAlbedo = firstWeightFloat * vertexStratigraphy[0].layerMatteAlbedosRgb[bandSlot] +
                                        secondWeightFloat * vertexStratigraphy[1].layerMatteAlbedosRgb[bandSlot] +
                                        thirdWeightFloat * vertexStratigraphy[2].layerMatteAlbedosRgb[bandSlot];
        modulatedBands[bandSlot] =
            modulateStratumMatteAlbedoRgb(mineralAlbedo, combinedDamageFloat, surfaceTemperatureKelvin);
    }

    const double exhumationDepthMeters =
        std::max(0.0, horizonElevationMeters - baseElevationMeters) + impactSample.excavationDepthMeters;
    glm::vec3 surfaceAlbedo =
        evaluateStratigraphicAlbedoAtExhumationDepth(thicknesses, modulatedBands, exhumationDepthMeters);
    if (impactSample.ejectaThicknessMeters > 0.0) {
        const double ejectaOpacity = -std::expm1(-std::min(impactSample.ejectaThicknessMeters / 4.0, 24.0));
        const glm::vec3 excavatedEjectaAlbedo = evaluateStratigraphicAlbedoAtExhumationDepth(
            thicknesses, modulatedBands, exhumationDepthMeters + impactSample.excavatedEjectaStrataDepthMeters);
        surfaceAlbedo = glm::mix(surfaceAlbedo, excavatedEjectaAlbedo, static_cast<float>(ejectaOpacity));
    }

    const float effectiveHorizonFloat = static_cast<float>(horizonElevationMeters);
    const float capContact = effectiveHorizonFloat - thicknesses[0];
    const float upperContact = capContact - thicknesses[1];
    const float lowerContact = upperContact - thicknesses[2];
    result.matteAlbedoRgb = surfaceAlbedo;
    result.stratigraphy = StratigraphicColumnSample{
        .horizonElevationMeters = effectiveHorizonFloat,
        .contactElevationsMeters = {capContact, upperContact, lowerContact},
        .bandMatteAlbedosRgb = modulatedBands,
        .valid = true,
    };
    return result;
}

} // namespace derivean::engine::surfaceExplorer
