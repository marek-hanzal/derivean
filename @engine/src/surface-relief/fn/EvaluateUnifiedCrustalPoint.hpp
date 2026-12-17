// Cohesive single-owner unified crustal surface point evaluator (358 lines): combines regional cascade elevation,
// exposed-bedrock vs. granular optical stratigraphy, dark quenched-crust albedo, horizon-aligned vertical wall
// stratigraphy with roof-matched surface drape, and effective radiative skin temperature.
#pragma once

#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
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
#include <limits>

namespace derivean::engine::surfaceExplorer {

struct UnifiedCrustalPointEvaluation {
    double elevationMeters = 0.0;
    float effectiveTemperatureKelvin = 0.0f;
    glm::vec3 matteAlbedoRgb{0.14f, 0.125f, 0.105f};
    StratigraphicColumnSample stratigraphy{};
    float mobileFluidDepthMeters = 0.0f;
    float overhangFloorElevationMeters = 0.0f;
    float overhangCeilingElevationMeters = 0.0f;
    float overhangRoofElevationMeters = 0.0f;
    bool hasOverhangGap = false;
};

// Builds a vertical stratigraphic wall column anchored to `surfaceElevationMeters + exhumationDepthMeters` so that
// vertical voxel risers at `z == surfaceElevationMeters` resolve the exact same exposed stratum as the horizontal roof
// (`surfaceAlbedoRgb`). When regolith or ejecta drape is present, shallow vertical steps within the drape depth match
// `surfaceAlbedoRgb` exactly while deeper subsurface contacts remain intact on tall bare bedrock cliffs.
[[nodiscard]] inline StratigraphicColumnSample buildStratigraphicWallColumn(
    double surfaceElevationMeters, double exhumationDepthMeters,
    const std::array<float, 3U>& upperLayerThicknessesMeters,
    const std::array<glm::vec3, surfaceStratigraphyLayerCount>& baseWallBandAlbedosRgb,
    const glm::vec3& surfaceAlbedoRgb, float surfaceDrapeWeight, double surfaceDrapeDepthMeters) noexcept {
    const double safeElevationMeters = std::isfinite(surfaceElevationMeters) ? surfaceElevationMeters : 0.0;
    const double safeExhumationDepthMeters = std::max(exhumationDepthMeters, 0.0);
    const double capThicknessMeters = std::max(static_cast<double>(upperLayerThicknessesMeters[0U]), 0.0);
    const double upperThicknessMeters = std::max(static_cast<double>(upperLayerThicknessesMeters[1U]), 0.0);
    const double lowerThicknessMeters = std::max(static_cast<double>(upperLayerThicknessesMeters[2U]), 0.0);
    const double capBaseDepthMeters = capThicknessMeters;
    const double upperBaseDepthMeters = capBaseDepthMeters + upperThicknessMeters;
    const double lowerBaseDepthMeters = upperBaseDepthMeters + lowerThicknessMeters;

    const double effectiveHorizonMeters = safeElevationMeters + safeExhumationDepthMeters;
    std::array<double, 3U> contactElevationsDouble{
        effectiveHorizonMeters - capBaseDepthMeters,
        effectiveHorizonMeters - upperBaseDepthMeters,
        effectiveHorizonMeters - lowerBaseDepthMeters,
    };

    const float clampedDrapeWeight = std::clamp(surfaceDrapeWeight, 0.0f, 1.0f);
    if (clampedDrapeWeight > 1.0e-4f && surfaceDrapeDepthMeters > 0.0) {
        std::size_t continuousTopBand = surfaceStratigraphyLayerCount - 1U;
        if (safeExhumationDepthMeters < capBaseDepthMeters) {
            continuousTopBand = 0U;
        } else if (safeExhumationDepthMeters < upperBaseDepthMeters) {
            continuousTopBand = 1U;
        } else if (safeExhumationDepthMeters < lowerBaseDepthMeters) {
            continuousTopBand = 2U;
        }
        if (continuousTopBand < 3U) {
            const double drapeBottomElevationMeters = safeElevationMeters - surfaceDrapeDepthMeters;
            contactElevationsDouble[continuousTopBand] =
                std::min(contactElevationsDouble[continuousTopBand], drapeBottomElevationMeters);
            for (std::size_t deeperSlot = continuousTopBand + 1U; deeperSlot < 3U; ++deeperSlot) {
                contactElevationsDouble[deeperSlot] =
                    std::min(contactElevationsDouble[deeperSlot], contactElevationsDouble[deeperSlot - 1U]);
            }
        }
    }

    const std::array<float, 3U> contactElevationsMeters{
        static_cast<float>(contactElevationsDouble[0U]),
        static_cast<float>(contactElevationsDouble[1U]),
        static_cast<float>(contactElevationsDouble[2U]),
    };

    const auto quantizeVoxelLayer = [](double elevationMeters) noexcept -> std::int32_t {
        if (!std::isfinite(elevationMeters)) {
            return 0;
        }
        const double scaledLayers = elevationMeters * static_cast<double>(surfaceVoxelLayersPerMeter);
        const double clampedLayers =
            std::clamp(scaledLayers, static_cast<double>(std::numeric_limits<std::int32_t>::min()),
                       static_cast<double>(std::numeric_limits<std::int32_t>::max()));
        return static_cast<std::int32_t>(std::llround(clampedLayers));
    };

    const std::int32_t surfaceTopVoxelLayer = quantizeVoxelLayer(safeElevationMeters);
    std::size_t activeTopBand = surfaceStratigraphyLayerCount - 1U;
    for (std::size_t contactSlot = 0U; contactSlot < 3U; ++contactSlot) {
        if (quantizeVoxelLayer(static_cast<double>(contactElevationsMeters[contactSlot])) < surfaceTopVoxelLayer) {
            activeTopBand = contactSlot;
            break;
        }
    }

    std::array<glm::vec3, surfaceStratigraphyLayerCount> wallBandAlbedosRgb{};
    for (std::size_t bandSlot = 0U; bandSlot < surfaceStratigraphyLayerCount; ++bandSlot) {
        if (bandSlot == activeTopBand) {
            wallBandAlbedosRgb[bandSlot] = surfaceAlbedoRgb;
        } else if (clampedDrapeWeight > 1.0e-4f) {
            wallBandAlbedosRgb[bandSlot] =
                glm::mix(baseWallBandAlbedosRgb[bandSlot], surfaceAlbedoRgb, clampedDrapeWeight);
        } else {
            wallBandAlbedosRgb[bandSlot] = baseWallBandAlbedosRgb[bandSlot];
        }
    }

    return StratigraphicColumnSample{
        .horizonElevationMeters = static_cast<float>(effectiveHorizonMeters),
        .contactElevationsMeters = contactElevationsMeters,
        .bandMatteAlbedosRgb = wallBandAlbedosRgb,
        .valid = true,
    };
}

// Evaluates unified optical stratigraphy, exposed unweathered bedrock vs. comminuted granular regolith contrast,
// crater ejecta, and dark quenched-crust fluid levees from a solved Stage A / Stage B / Stage C cascade sample.
[[nodiscard]] inline UnifiedCrustalPointEvaluation evaluateUnifiedCrustalSurfacePointFromCascade(
    const regionalCrustCascade::RegionalCrustTileSample& cascadeSample, double baseElevationMeters,
    const std::array<double, 3U>& vertexHorizonElevationsMeters,
    const std::array<CellStratigraphySummary, 3U>& vertexStratigraphy, const std::array<double, 3U>& barycentricWeights,
    bool hasStratigraphy, float surfaceTemperatureKelvin, const glm::vec3& fallbackMatteAlbedoRgb) noexcept {
    static_cast<void>(vertexHorizonElevationsMeters);
    UnifiedCrustalPointEvaluation result{};
    result.elevationMeters = cascadeSample.isTriviallyFlat ? baseElevationMeters : cascadeSample.elevationMeters;
    if (!cascadeSample.isTriviallyFlat && cascadeSample.hasOverhangGap &&
        cascadeSample.overhangCeilingElevationMeters > cascadeSample.overhangFloorElevationMeters) {
        result.hasOverhangGap = true;
        result.overhangFloorElevationMeters = cascadeSample.overhangFloorElevationMeters;
        result.overhangCeilingElevationMeters = cascadeSample.overhangCeilingElevationMeters;
        result.overhangRoofElevationMeters = cascadeSample.overhangRoofElevationMeters;
    }
    const float effectiveTemperature =
        std::max(surfaceTemperatureKelvin, cascadeSample.radiantTemperatureOverrideKelvin);
    result.effectiveTemperatureKelvin = effectiveTemperature;
    result.mobileFluidDepthMeters = std::max(0.0f, cascadeSample.mobileFluidThicknessMeters);

    const double granularThickness = std::max(static_cast<double>(cascadeSample.granularThicknessMeters), 0.0);
    const double granularCoverFraction =
        granularThickness > 0.0 ? -std::expm1(-std::min(granularThickness / 1.4, 24.0)) : 0.0;
    const float granularCoverFloat = static_cast<float>(granularCoverFraction);
    // Steep bare intact bedrock cliffs (thin/absent granular cover) expose fresh unweathered subsurface EOS rock
    // instead of averaging into dusty comminuted regolith; thick granular aprons blend toward comminuted mixed scree.
    // Impact crater breccia modulates optical comminution albedo cleanly without leaking into tectonic damage channels.
    const double opticalRockDamage = std::clamp(static_cast<double>(cascadeSample.rockDamage) +
                                                    (1.0 - static_cast<double>(cascadeSample.rockDamage)) *
                                                        static_cast<double>(cascadeSample.impactBrecciaDamage),
                                                0.0, 1.0);
    const float intactBedrockDamageFloat =
        static_cast<float>(std::clamp(opticalRockDamage * (0.20 + 0.80 * granularCoverFraction), 0.0, 1.0));
    const float granularRegolithDamageFloat = static_cast<float>(
        std::clamp(opticalRockDamage + (1.0 - opticalRockDamage) * 0.55 * granularCoverFraction, 0.0, 1.0));
    const float quenchedFraction = std::clamp(cascadeSample.quenchedCrustFraction, 0.0f, 1.0f);
    const auto applyQuenchedCrustDarkening = [&](const glm::vec3& albedoRgb) noexcept -> glm::vec3 {
        if (!(quenchedFraction > 1.0e-4f)) {
            return albedoRgb;
        }
        // Quenched glassy/basaltic solidified fluid banks/levees (EOS low-reflectance chill margin ~0.04-0.06).
        const glm::vec3 quenchedAlbedo =
            glm::clamp(albedoRgb * 0.42f, glm::vec3{0.040f, 0.038f, 0.036f}, glm::vec3{0.062f, 0.058f, 0.054f});
        return glm::mix(albedoRgb, quenchedAlbedo, quenchedFraction);
    };

    if (!hasStratigraphy) {
        const glm::vec3 baseAlbedo =
            (intactBedrockDamageFloat > 0.0f || effectiveTemperature > 900.0f)
                ? modulateStratumMatteAlbedoRgb(fallbackMatteAlbedoRgb, intactBedrockDamageFloat, effectiveTemperature)
                : fallbackMatteAlbedoRgb;
        result.matteAlbedoRgb = applyQuenchedCrustDarkening(baseAlbedo);
        return result;
    }

    const float weightFirst = static_cast<float>(barycentricWeights[0]);
    const float weightSecond = static_cast<float>(barycentricWeights[1]);
    const float weightThird = static_cast<float>(barycentricWeights[2]);

    std::array<float, 3U> thicknesses{};
    for (std::size_t layerSlot = 0U; layerSlot < 3U; ++layerSlot) {
        thicknesses[layerSlot] = weightFirst * vertexStratigraphy[0].upperLayerThicknessesMeters[layerSlot] +
                                 weightSecond * vertexStratigraphy[1].upperLayerThicknessesMeters[layerSlot] +
                                 weightThird * vertexStratigraphy[2].upperLayerThicknessesMeters[layerSlot];
    }

    std::array<glm::vec3, surfaceStratigraphyLayerCount> intactBands{};
    std::array<glm::vec3, surfaceStratigraphyLayerCount> regolithBands{};
    std::array<glm::vec3, surfaceStratigraphyLayerCount> quenchedIntactBands{};
    for (std::size_t bandSlot = 0U; bandSlot < surfaceStratigraphyLayerCount; ++bandSlot) {
        const glm::vec3 mineralAlbedo = weightFirst * vertexStratigraphy[0].layerMatteAlbedosRgb[bandSlot] +
                                        weightSecond * vertexStratigraphy[1].layerMatteAlbedosRgb[bandSlot] +
                                        weightThird * vertexStratigraphy[2].layerMatteAlbedosRgb[bandSlot];
        intactBands[bandSlot] =
            modulateStratumMatteAlbedoRgb(mineralAlbedo, intactBedrockDamageFloat, effectiveTemperature);
        regolithBands[bandSlot] =
            modulateStratumMatteAlbedoRgb(mineralAlbedo, granularRegolithDamageFloat, effectiveTemperature);
        quenchedIntactBands[bandSlot] = applyQuenchedCrustDarkening(intactBands[bandSlot]);
    }

    const double exhumationDepthMeters = std::max(static_cast<double>(cascadeSample.exhumationDepthMeters), 0.0);
    glm::vec3 surfaceAlbedo =
        evaluateStratigraphicAlbedoAtExhumationDepth(thicknesses, intactBands, exhumationDepthMeters);
    // Conserved granular regolith/talus drapes comminuted rock sourced from higher up the cliff across lower contacts.
    if (granularCoverFraction > 1.0e-4) {
        const double sourceScreeDepth = std::max(0.0, exhumationDepthMeters - 2.5 * granularThickness - 18.0);
        const glm::vec3 screeAlbedo =
            evaluateStratigraphicAlbedoAtExhumationDepth(thicknesses, regolithBands, sourceScreeDepth);
        surfaceAlbedo = glm::mix(surfaceAlbedo, screeAlbedo, 0.82f * granularCoverFloat);
    }
    const float clampedEjectaOpacity = std::clamp(cascadeSample.ejectaOpacity, 0.0f, 1.0f);
    if (clampedEjectaOpacity > 0.0f) {
        const glm::vec3 ejectaAlbedo = evaluateStratigraphicAlbedoAtExhumationDepth(
            thicknesses, regolithBands, static_cast<double>(cascadeSample.ejectaExhumationDepthMeters));
        surfaceAlbedo = glm::mix(surfaceAlbedo, ejectaAlbedo, clampedEjectaOpacity);
    }
    surfaceAlbedo = applyQuenchedCrustDarkening(surfaceAlbedo);

    const float surfaceDrapeWeight = std::clamp(std::max(granularCoverFloat, clampedEjectaOpacity), 0.0f, 1.0f);
    const double regolithDrapeDepthMeters =
        std::max(granularThickness, 0.75 * static_cast<double>(std::clamp(surfaceDrapeWeight / 0.15f, 0.0f, 1.0f)));
    result.matteAlbedoRgb = surfaceAlbedo;
    result.stratigraphy =
        buildStratigraphicWallColumn(result.elevationMeters, exhumationDepthMeters, thicknesses, quenchedIntactBands,
                                     surfaceAlbedo, surfaceDrapeWeight, regolithDrapeDepthMeters);
    return result;
}

// SINGLE AUTHORITATIVE TERRAIN ELEVATION & STRATIGRAPHY EVALUATOR for L_surface + craters (>64 km far horizon and
// synthetic fixtures lacking regional cascade tiles).
[[nodiscard]] inline UnifiedCrustalPointEvaluation evaluateUnifiedCrustalSurfacePoint(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, const std::array<double, 3U>& vertexElevationsMeters,
    const std::array<double, 3U>& vertexDamages, const std::array<double, 3U>& vertexHorizonElevationsMeters,
    const std::array<double, 3U>& vertexSlopeMagnitudes,
    const std::array<CellStratigraphySummary, 3U>& vertexStratigraphy, const std::array<double, 3U>& barycentricWeights,
    double characteristicCellSpacingMeters, bool hasPlasticDamage, bool hasStratigraphy, float surfaceTemperatureKelvin,
    const glm::vec3& fallbackMatteAlbedoRgb, const simulation::crustalImpacts::ImpactCraterCatalog* impactCatalog,
    const simulation::crustalImpacts::ImpactCraterSpatialIndex* impactSpatialIndex,
    bool macroCratersOnly = false) noexcept {
    UnifiedCrustalPointEvaluation result{};
    result.effectiveTemperatureKelvin = surfaceTemperatureKelvin;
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
        impactSample = macroCratersOnly
                           ? simulation::crustalImpacts::evaluateMacroAndBandZeroImpactCratersAtDirection(
                                 surfaceGrid, *impactCatalog, *impactSpatialIndex, unitDirection, nearestCellIndex)
                           : simulation::crustalImpacts::evaluateImpactCraterCatalogAtDirection(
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
    float ejectaOpacityFloat = 0.0f;
    if (impactSample.ejectaThicknessMeters > 0.0) {
        const double ejectaOpacity = -std::expm1(-std::min(impactSample.ejectaThicknessMeters / 4.0, 24.0));
        ejectaOpacityFloat = static_cast<float>(ejectaOpacity);
        const glm::vec3 excavatedEjectaAlbedo = evaluateStratigraphicAlbedoAtExhumationDepth(
            thicknesses, modulatedBands, exhumationDepthMeters + impactSample.excavatedEjectaStrataDepthMeters);
        surfaceAlbedo = glm::mix(surfaceAlbedo, excavatedEjectaAlbedo, ejectaOpacityFloat);
    }

    const double ejectaDrapeDepthMeters =
        std::max(std::max(impactSample.ejectaThicknessMeters, 0.0),
                 0.75 * static_cast<double>(std::clamp(ejectaOpacityFloat / 0.15f, 0.0f, 1.0f)));
    result.matteAlbedoRgb = surfaceAlbedo;
    result.stratigraphy =
        buildStratigraphicWallColumn(result.elevationMeters, exhumationDepthMeters, thicknesses, modulatedBands,
                                     surfaceAlbedo, ejectaOpacityFloat, ejectaDrapeDepthMeters);
    return result;
}

} // namespace derivean::engine::surfaceExplorer
