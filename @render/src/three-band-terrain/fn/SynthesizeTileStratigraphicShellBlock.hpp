#pragma once

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"
#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/BilinearGridStencil.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::render::world::detail {

struct BandBSampledNodeRecord {
    double elevationMeters = 0.0;
    glm::vec3 linearAlbedo{0.18f, 0.16f, 0.14f};
    glm::vec3 bedrockSubstrateAlbedo{0.20f, 0.18f, 0.16f};
    engine::surfaceExplorer::SurfaceOpticalProperties opticalProperties{};
    float surfaceTemperatureKelvin = 285.0f;
    float bareBedrockExposure = 0.0f;
    float overburdenCoverFraction = 0.0f;
    float snowIceCoverFraction = 0.0f;
    float bedrockCompetenceFraction = 0.5f;
    float brittleDamageFraction = 0.0f;
    float seepageWetnessFraction = 0.0f;
    float stratifiedSequenceThicknessMeters = 0.0f;
    float coarseClasticFraction = 0.0f;
    float fineClasticFraction = 0.0f;
    float carbonateFraction = 0.0f;
    bool authoritativeMoltenPlate = false;
};

[[nodiscard]] inline BandBSampledNodeRecord interpolateBandBNodeAttributes(
    std::span<const BandBSampledNodeRecord> gridNodes, std::uint32_t gridSide, double originEastMeters,
    double originSouthMeters, double nodeSpacingMeters, double eastMeters, double southMeters) noexcept {
    const BilinearGridStencil stencil = computeBilinearGridStencil(gridSide, originEastMeters, originSouthMeters,
                                                                   nodeSpacingMeters, eastMeters, southMeters, 0.0);
    const auto& nodeZeroZero = gridNodes[stencil.indexZeroZero];
    const auto& nodeOneZero = gridNodes[stencil.indexOneZero];
    const auto& nodeZeroOne = gridNodes[stencil.indexZeroOne];
    const auto& nodeOneOne = gridNodes[stencil.indexOneOne];

    BandBSampledNodeRecord blended{};
    blended.linearAlbedo =
        stencil.weightZeroZero * nodeZeroZero.linearAlbedo + stencil.weightOneZero * nodeOneZero.linearAlbedo +
        stencil.weightZeroOne * nodeZeroOne.linearAlbedo + stencil.weightOneOne * nodeOneOne.linearAlbedo;
    blended.surfaceTemperatureKelvin =
        stencil.blendScalar(nodeZeroZero.surfaceTemperatureKelvin, nodeOneZero.surfaceTemperatureKelvin,
                            nodeZeroOne.surfaceTemperatureKelvin, nodeOneOne.surfaceTemperatureKelvin);
    blended.opticalProperties.roughness =
        stencil.blendScalar(nodeZeroZero.opticalProperties.roughness, nodeOneZero.opticalProperties.roughness,
                            nodeZeroOne.opticalProperties.roughness, nodeOneOne.opticalProperties.roughness);
    blended.opticalProperties.wetness =
        stencil.blendScalar(nodeZeroZero.opticalProperties.wetness, nodeOneZero.opticalProperties.wetness,
                            nodeZeroOne.opticalProperties.wetness, nodeOneOne.opticalProperties.wetness);
    blended.opticalProperties.exposedBedrockStrata = stencil.blendScalar(
        nodeZeroZero.opticalProperties.exposedBedrockStrata, nodeOneZero.opticalProperties.exposedBedrockStrata,
        nodeZeroOne.opticalProperties.exposedBedrockStrata, nodeOneOne.opticalProperties.exposedBedrockStrata);
    blended.opticalProperties.snowIceCover =
        stencil.blendScalar(nodeZeroZero.opticalProperties.snowIceCover, nodeOneZero.opticalProperties.snowIceCover,
                            nodeZeroOne.opticalProperties.snowIceCover, nodeOneOne.opticalProperties.snowIceCover);
    blended.opticalProperties.mineralGrainScale = stencil.blendScalar(
        nodeZeroZero.opticalProperties.mineralGrainScale, nodeOneZero.opticalProperties.mineralGrainScale,
        nodeZeroOne.opticalProperties.mineralGrainScale, nodeOneOne.opticalProperties.mineralGrainScale);
    blended.bareBedrockExposure = stencil.blendScalar(nodeZeroZero.bareBedrockExposure, nodeOneZero.bareBedrockExposure,
                                                      nodeZeroOne.bareBedrockExposure, nodeOneOne.bareBedrockExposure);
    blended.overburdenCoverFraction =
        stencil.blendScalar(nodeZeroZero.overburdenCoverFraction, nodeOneZero.overburdenCoverFraction,
                            nodeZeroOne.overburdenCoverFraction, nodeOneOne.overburdenCoverFraction);
    blended.snowIceCoverFraction =
        stencil.blendScalar(nodeZeroZero.snowIceCoverFraction, nodeOneZero.snowIceCoverFraction,
                            nodeZeroOne.snowIceCoverFraction, nodeOneOne.snowIceCoverFraction);
    blended.authoritativeMoltenPlate = nodeZeroZero.authoritativeMoltenPlate || nodeOneZero.authoritativeMoltenPlate ||
                                       nodeZeroOne.authoritativeMoltenPlate || nodeOneOne.authoritativeMoltenPlate;
    return blended;
}

// Synthesizes a 100% data-driven CompiledStratigraphicShellBlock strictly from the tile's sampled bedrock relief,
// constituent column thicknesses, competence contrast, brittle damage, and seepage wetness. Smooth soil-covered or
// uniform low-relief tiles emit horizonCount = 0 so Band B never places synthetic terraces onto smooth slopes.
[[nodiscard]] inline engine::breaklineMeshlets::CompiledStratigraphicShellBlock synthesizeTileStratigraphicShellBlock(
    double originEastMeters, double originSouthMeters, double minimumElevationMeters, double maximumElevationMeters,
    double maximumTileSlopeMagnitude, std::span<const BandBSampledNodeRecord> sampledNodes,
    bool& hasActiveShellBlockOut) noexcept {
    using namespace engine::breaklineMeshlets;
    hasActiveShellBlockOut = false;
    CompiledStratigraphicShellBlock shellBlock{};

    const double tileReliefMeters = maximumElevationMeters - minimumElevationMeters;
    if (sampledNodes.empty() || tileReliefMeters < 8.0 || maximumTileSlopeMagnitude < 0.48) {
        return shellBlock;
    }

    float maximumSteepBedrockWeight = 0.0f;
    double meanStratifiedThicknessMeters = 0.0;
    double meanCoarseFraction = 0.0;
    double meanFineFraction = 0.0;
    double meanCarbonateFraction = 0.0;
    double meanDamageFraction = 0.0;
    double minimumCompetence = 1.0;
    double maximumCompetence = 0.0;
    for (const BandBSampledNodeRecord& node : sampledNodes) {
        const float exposedWeight =
            std::clamp(node.bareBedrockExposure * (1.0f - node.overburdenCoverFraction), 0.0f, 1.0f);
        maximumSteepBedrockWeight = std::max(maximumSteepBedrockWeight, exposedWeight);
        meanStratifiedThicknessMeters += static_cast<double>(node.stratifiedSequenceThicknessMeters);
        meanCoarseFraction += static_cast<double>(node.coarseClasticFraction);
        meanFineFraction += static_cast<double>(node.fineClasticFraction);
        meanCarbonateFraction += static_cast<double>(node.carbonateFraction);
        meanDamageFraction += static_cast<double>(node.brittleDamageFraction);
        minimumCompetence = std::min(minimumCompetence, static_cast<double>(node.bedrockCompetenceFraction));
        maximumCompetence = std::max(maximumCompetence, static_cast<double>(node.bedrockCompetenceFraction));
    }
    const double inverseCount = 1.0 / static_cast<double>(sampledNodes.size());
    meanStratifiedThicknessMeters *= inverseCount;
    meanCoarseFraction *= inverseCount;
    meanFineFraction *= inverseCount;
    meanCarbonateFraction *= inverseCount;
    meanDamageFraction *= inverseCount;

    const double lithologicContrast =
        std::clamp(std::min(meanCoarseFraction + meanCarbonateFraction, meanFineFraction) * 3.0 +
                       (maximumCompetence - minimumCompetence) * 1.5,
                   0.0, 1.0);
    if (maximumSteepBedrockWeight < 0.25f || (meanStratifiedThicknessMeters < 4.0 && lithologicContrast < 0.10)) {
        return shellBlock;
    }

    const double paddedMinimumElevation = minimumElevationMeters - 4.0;
    const double paddedMaximumElevation = maximumElevationMeters + 4.0;
    const double spannedElevationMeters = paddedMaximumElevation - paddedMinimumElevation;
    const std::uint32_t horizonCount =
        static_cast<std::uint32_t>(std::clamp(static_cast<int>(std::lround(spannedElevationMeters / 18.0)), 4,
                                              static_cast<int>(maximumStratigraphicShellHorizons)));
    const double horizonThicknessMeters = spannedElevationMeters / static_cast<double>(horizonCount);
    const float maximumRecessionMeters = static_cast<float>(std::clamp(
        std::min(3.5, 0.10 * tileReliefMeters) * std::clamp(0.35 + 0.65 * lithologicContrast, 0.25, 1.0), 0.35, 3.5));

    shellBlock.referenceOriginAndDipGradients = {static_cast<float>(originEastMeters),
                                                 static_cast<float>(originSouthMeters), 0.0f, 0.0f};
    shellBlock.shellDepthAndTransitionMeters = {maximumRecessionMeters, static_cast<float>(bandBMinimumDistanceMeters),
                                                static_cast<float>(bandBMinimumDistanceMeters + 800.0),
                                                static_cast<float>(bandBMaximumHalfExtentMeters - 6'000.0)};
    shellBlock.farTransitionAndElevationBoundsMeters = {static_cast<float>(bandBMaximumHalfExtentMeters),
                                                        static_cast<float>(paddedMinimumElevation),
                                                        static_cast<float>(paddedMaximumElevation), 0.0f};
    shellBlock.horizonCount = horizonCount;

    const float jointAmplitudeMeters = static_cast<float>(std::clamp(0.08 + 0.32 * meanDamageFraction, 0.06, 0.45));
    const float partingNotchMeters = static_cast<float>(std::clamp(0.18 * maximumRecessionMeters, 0.05, 0.55));
    shellBlock.cleavageFrame = JointCleavageFrame{
        .primaryJointNormalAndSpacingMeters = {0.8660254f, 0.0f, 0.5f, 18.0f},
        .secondaryJointNormalAndSpacingMeters = {-0.5f, 0.0f, 0.8660254f, 26.0f},
        .beddingPlaneNormalAndSpacingMeters = {0.0f, 1.0f, 0.0f, static_cast<float>(horizonThicknessMeters)},
        .cleavageModulationParameters = {jointAmplitudeMeters, partingNotchMeters,
                                         static_cast<float>(std::clamp(0.25 + 0.65 * meanDamageFraction, 0.2, 0.9)),
                                         static_cast<float>(std::clamp(0.15 + 0.45 * meanDamageFraction, 0.1, 0.6))},
    };

    for (std::uint32_t horizonIndex = 0U; horizonIndex < horizonCount; ++horizonIndex) {
        const double bandBottom = paddedMinimumElevation + static_cast<double>(horizonIndex) * horizonThicknessMeters;
        const double bandTop = bandBottom + horizonThicknessMeters;
        glm::vec3 bandAlbedoSum{0.0f, 0.0f, 0.0f};
        float bandRoughnessSum = 0.0f;
        float bandCompetenceSum = 0.0f;
        float bandWetnessSum = 0.0f;
        float bandDamageSum = 0.0f;
        std::uint32_t bandSampleCount = 0U;

        for (const BandBSampledNodeRecord& node : sampledNodes) {
            if (node.elevationMeters >= bandBottom && node.elevationMeters <= bandTop) {
                bandAlbedoSum += node.bedrockSubstrateAlbedo;
                bandRoughnessSum += node.opticalProperties.roughness;
                bandCompetenceSum += node.bedrockCompetenceFraction;
                bandWetnessSum += std::max(node.seepageWetnessFraction, node.opticalProperties.wetness);
                bandDamageSum += node.brittleDamageFraction;
                ++bandSampleCount;
            }
        }
        const float inverseBandSamples = bandSampleCount > 0U ? (1.0f / static_cast<float>(bandSampleCount)) : 0.0f;
        const glm::vec3 baseAlbedo =
            bandSampleCount > 0U ? (bandAlbedoSum * inverseBandSamples) : sampledNodes[0U].bedrockSubstrateAlbedo;
        const float observedCompetence = bandSampleCount > 0U ? (bandCompetenceSum * inverseBandSamples) : 0.55f;
        const bool competentBand = (horizonIndex % 2U) == 0U;
        const float contrastDelta = static_cast<float>(0.24 * std::clamp(lithologicContrast, 0.15, 1.0));
        const float cementation =
            std::clamp(observedCompetence + (competentBand ? contrastDelta : -contrastDelta), 0.18f, 0.95f);
        const float recessionMeters = maximumRecessionMeters * std::clamp(1.0f - cementation, 0.0f, 1.0f);
        const float roughness = std::clamp((bandSampleCount > 0U ? bandRoughnessSum * inverseBandSamples : 0.84f) +
                                               (competentBand ? -0.04f : 0.06f),
                                           0.35f, 0.98f);
        const float wetness = bandSampleCount > 0U ? std::clamp(bandWetnessSum * inverseBandSamples, 0.0f, 1.0f) : 0.0f;
        const float damage = bandSampleCount > 0U ? std::clamp(bandDamageSum * inverseBandSamples, 0.0f, 1.0f)
                                                  : static_cast<float>(meanDamageFraction);
        const float albedoTone = competentBand ? 1.06f : 0.88f;
        shellBlock.horizons[horizonIndex] = StratigraphicHorizonRecord{
            .elevationRecessionAndCementation = {static_cast<float>(bandBottom), static_cast<float>(bandTop),
                                                 recessionMeters, cementation},
            .dryReflectanceAndRoughness = {std::clamp(baseAlbedo.x * albedoTone, 0.02f, 0.92f),
                                           std::clamp(baseAlbedo.y * albedoTone, 0.02f, 0.92f),
                                           std::clamp(baseAlbedo.z * albedoTone, 0.02f, 0.92f), roughness},
            .wetnessDamageAndSharpness = {std::clamp(0.45f * wetness, 0.0f, 0.55f), wetness, damage,
                                          competentBand ? 0.82f : 0.45f},
        };
    }

    shellBlock = sanitizeCompiledStratigraphicShellBlock(shellBlock);
    hasActiveShellBlockOut = shellBlock.horizonCount > 0U && shellBlock.shellDepthAndTransitionMeters.x > 1.0e-4f;
    return shellBlock;
}

} // namespace derivean::render::world::detail
