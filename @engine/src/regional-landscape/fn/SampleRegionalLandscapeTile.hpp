// Cohesive regional-tile bicubic Catmull-Rom elevation/gradient sampling, shared bilinear stencil resolution,
// bilinear process-weight interpolation, horizontal basin water-level resolution, and 12-tile partition-of-unity
// blending (301 lines).
#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalTileBlendSet.hpp"
#include "regional-landscape/schema/RegionalLandscapeSample.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileData.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::engine::regionalLandscape {

struct SingleTileInterpolatedSample {
    double elevationDeltaMeters = 0.0;
    glm::dvec2 gradientEastNorth{0.0, 0.0};
    double constructiveVolcanicDeltaMeters = 0.0;
    double fluvialIncisionDeltaMeters = 0.0;
    double glacialReliefDeltaMeters = 0.0;
    double drainageAreaLog = 0.0;
    double exposedBedrockResistance = 0.5;
    double exposedBedrockWeight = 0.0;
    double sedimentAlluviumDepthMeters = 0.0;
    double talusDepthMeters = 0.0;
    double valleyChannelWeight = 0.0;
    double faultFractureWeight = 0.0;
    double lakeWaterDepthMeters = 0.0;
    double lakeSurfaceElevationMeters = 0.0;
    double lakeWetWeight = 0.0;
    double glacialTroughWeight = 0.0;
    double volcanicConeWeight = 0.0;
    double volcanicCalderaWeight = 0.0;
};

[[nodiscard]] inline double computeRegionalFilterWidthAttenuation(double filterWidthMeters) noexcept {
    if (!std::isfinite(filterWidthMeters) || filterWidthMeters <= filterWidthAttenuationStartMeters) {
        return 1.0;
    }
    if (filterWidthMeters >= filterWidthAttenuationEndMeters) {
        return 0.0;
    }
    const double fraction = (filterWidthMeters - filterWidthAttenuationStartMeters) /
                            (filterWidthAttenuationEndMeters - filterWidthAttenuationStartMeters);
    return 1.0 - fraction * fraction * (3.0 - 2.0 * fraction);
}

namespace detail {

struct TileCellBilinearStencil {
    std::uint32_t baseColumn = 0U;
    std::uint32_t baseRow = 0U;
    double fractionU = 0.0;
    double fractionV = 0.0;
    double weightZeroZero = 1.0;
    double weightOneZero = 0.0;
    double weightZeroOne = 0.0;
    double weightOneOne = 0.0;
};

[[nodiscard]] inline TileCellBilinearStencil resolveTileCellBilinearStencil(std::uint32_t gridSide, double localGridU,
                                                                            double localGridV) noexcept {
    const double maximumCoordinate = static_cast<double>(gridSide - 2U) - 1.0e-7;
    const double clampedU = std::clamp(localGridU, 1.0, maximumCoordinate);
    const double clampedV = std::clamp(localGridV, 1.0, maximumCoordinate);
    const auto baseColumn = static_cast<std::uint32_t>(std::floor(clampedU));
    const auto baseRow = static_cast<std::uint32_t>(std::floor(clampedV));
    const double fractionU = clampedU - static_cast<double>(baseColumn);
    const double fractionV = clampedV - static_cast<double>(baseRow);
    return TileCellBilinearStencil{
        .baseColumn = baseColumn,
        .baseRow = baseRow,
        .fractionU = fractionU,
        .fractionV = fractionV,
        .weightZeroZero = (1.0 - fractionU) * (1.0 - fractionV),
        .weightOneZero = fractionU * (1.0 - fractionV),
        .weightZeroOne = (1.0 - fractionU) * fractionV,
        .weightOneOne = fractionU * fractionV,
    };
}

inline void evaluateCatmullRomWeightsAndDerivatives(double fraction, std::array<double, 4U>& weightsOut,
                                                    std::array<double, 4U>& derivativesOut) noexcept {
    const double squared = fraction * fraction;
    const double cubed = squared * fraction;
    weightsOut[0U] = 0.5 * (-fraction + 2.0 * squared - cubed);
    weightsOut[1U] = 0.5 * (2.0 - 5.0 * squared + 3.0 * cubed);
    weightsOut[2U] = 0.5 * (fraction + 4.0 * squared - 3.0 * cubed);
    weightsOut[3U] = 0.5 * (-squared + cubed);
    derivativesOut[0U] = 0.5 * (-1.0 + 4.0 * fraction - 3.0 * squared);
    derivativesOut[1U] = 0.5 * (-10.0 * fraction + 9.0 * squared);
    derivativesOut[2U] = 0.5 * (1.0 + 8.0 * fraction - 9.0 * squared);
    derivativesOut[3U] = 0.5 * (-2.0 * fraction + 3.0 * squared);
}

} // namespace detail

// Evaluates exact C^1 Catmull-Rom bicubic elevationDeltaMeters + analytical East-North gradient via the exact 2x2
// cubed-sphere Jacobian, plus bilinear scalar material and process weights over a single solved tile.
[[nodiscard]] inline SingleTileInterpolatedSample sampleSingleRegionalLandscapeTile(
    const RegionalLandscapeTileData& tileData, const RegionalTileBlendWeight& blendWeight) noexcept {
    SingleTileInterpolatedSample sample{};
    if (tileData.uniformZero || tileData.nodes.empty() || tileData.gridSide < 4U) {
        return sample;
    }
    const std::uint32_t gridSide = tileData.gridSide;
    const detail::TileCellBilinearStencil stencil =
        detail::resolveTileCellBilinearStencil(gridSide, blendWeight.localGridU, blendWeight.localGridV);

    std::array<double, 4U> weightsU{};
    std::array<double, 4U> derivativesU{};
    std::array<double, 4U> weightsV{};
    std::array<double, 4U> derivativesV{};
    detail::evaluateCatmullRomWeightsAndDerivatives(stencil.fractionU, weightsU, derivativesU);
    detail::evaluateCatmullRomWeightsAndDerivatives(stencil.fractionV, weightsV, derivativesV);

    double bicubicValue = 0.0;
    double derivativeWithGridU = 0.0;
    double derivativeWithGridV = 0.0;
    const auto& nodes = tileData.nodes;
    for (std::uint32_t offsetV = 0U; offsetV < 4U; ++offsetV) {
        const std::size_t rowBase = static_cast<std::size_t>(stencil.baseRow + offsetV - 1U) * gridSide;
        double rowValue = 0.0;
        double rowDerivativeU = 0.0;
        for (std::uint32_t offsetU = 0U; offsetU < 4U; ++offsetU) {
            const double nodeElevation = static_cast<double>(
                nodes[rowBase + static_cast<std::size_t>(stencil.baseColumn + offsetU - 1U)].elevationDeltaMeters);
            rowValue += weightsU[offsetU] * nodeElevation;
            rowDerivativeU += derivativesU[offsetU] * nodeElevation;
        }
        bicubicValue += weightsV[offsetV] * rowValue;
        derivativeWithGridU += weightsV[offsetV] * rowDerivativeU;
        derivativeWithGridV += derivativesV[offsetV] * rowValue;
    }
    sample.elevationDeltaMeters = bicubicValue;
    sample.gradientEastNorth = derivativeWithGridU * blendWeight.localGridUGradientEastNorth +
                               derivativeWithGridV * blendWeight.localGridVGradientEastNorth;

    const std::size_t rowZero = static_cast<std::size_t>(stencil.baseRow) * gridSide;
    const std::size_t rowOne = static_cast<std::size_t>(stencil.baseRow + 1U) * gridSide;
    const RegionalLandscapeNode& cornerZeroZero = nodes[rowZero + stencil.baseColumn];
    const RegionalLandscapeNode& cornerOneZero = nodes[rowZero + stencil.baseColumn + 1U];
    const RegionalLandscapeNode& cornerZeroOne = nodes[rowOne + stencil.baseColumn];
    const RegionalLandscapeNode& cornerOneOne = nodes[rowOne + stencil.baseColumn + 1U];

    const auto bilinearFloat = [&](auto memberPointer) noexcept -> double {
        return stencil.weightZeroZero * static_cast<double>(cornerZeroZero.*memberPointer) +
               stencil.weightOneZero * static_cast<double>(cornerOneZero.*memberPointer) +
               stencil.weightZeroOne * static_cast<double>(cornerZeroOne.*memberPointer) +
               stencil.weightOneOne * static_cast<double>(cornerOneOne.*memberPointer);
    };
    const auto bilinearPacked = [&](auto memberPointer) noexcept -> double {
        return stencil.weightZeroZero * static_cast<double>(unpackRegionalUnitWeight(cornerZeroZero.*memberPointer)) +
               stencil.weightOneZero * static_cast<double>(unpackRegionalUnitWeight(cornerOneZero.*memberPointer)) +
               stencil.weightZeroOne * static_cast<double>(unpackRegionalUnitWeight(cornerZeroOne.*memberPointer)) +
               stencil.weightOneOne * static_cast<double>(unpackRegionalUnitWeight(cornerOneOne.*memberPointer));
    };

    sample.constructiveVolcanicDeltaMeters = bilinearFloat(&RegionalLandscapeNode::constructiveVolcanicDeltaMeters);
    sample.fluvialIncisionDeltaMeters = bilinearFloat(&RegionalLandscapeNode::fluvialIncisionDeltaMeters);
    sample.glacialReliefDeltaMeters = bilinearFloat(&RegionalLandscapeNode::glacialReliefDeltaMeters);
    sample.drainageAreaLog = bilinearFloat(&RegionalLandscapeNode::drainageAreaLog);
    sample.sedimentAlluviumDepthMeters = bilinearFloat(&RegionalLandscapeNode::sedimentAlluviumDepthMeters);
    sample.talusDepthMeters = bilinearFloat(&RegionalLandscapeNode::talusDepthMeters);
    sample.lakeWaterDepthMeters = bilinearFloat(&RegionalLandscapeNode::lakeWaterDepthMeters);
    const std::array<const RegionalLandscapeNode*, 4U> corners{&cornerZeroZero, &cornerOneZero, &cornerZeroOne,
                                                               &cornerOneOne};
    const std::array<double, 4U> cornerWeights{stencil.weightZeroZero, stencil.weightOneZero, stencil.weightZeroOne,
                                               stencil.weightOneOne};
    double lakeWetWeightSum = 0.0;
    double lakeSurfaceElevationSum = 0.0;
    for (std::size_t cornerIndex = 0U; cornerIndex < 4U; ++cornerIndex) {
        const std::uint16_t basinIndexPlusOne = corners[cornerIndex]->lakeBasinIndexPlusOne;
        if (basinIndexPlusOne != 0U &&
            static_cast<std::size_t>(basinIndexPlusOne - 1U) < tileData.lakeBasinSurfaceElevationsMeters.size()) {
            const double cornerWeight = cornerWeights[cornerIndex];
            lakeWetWeightSum += cornerWeight;
            lakeSurfaceElevationSum +=
                cornerWeight * static_cast<double>(tileData.lakeBasinSurfaceElevationsMeters[basinIndexPlusOne - 1U]);
        }
    }
    if (lakeWetWeightSum > 1.0e-5) {
        sample.lakeWetWeight = lakeWetWeightSum;
        sample.lakeSurfaceElevationMeters = lakeSurfaceElevationSum / lakeWetWeightSum;
    }
    sample.exposedBedrockResistance = bilinearPacked(&RegionalLandscapeNode::exposedBedrockResistanceNormalized);
    sample.exposedBedrockWeight = bilinearPacked(&RegionalLandscapeNode::exposedBedrockWeightNormalized);
    sample.valleyChannelWeight = bilinearPacked(&RegionalLandscapeNode::valleyChannelWeightNormalized);
    sample.faultFractureWeight = bilinearPacked(&RegionalLandscapeNode::faultFractureWeightNormalized);
    sample.glacialTroughWeight = bilinearPacked(&RegionalLandscapeNode::glacialTroughWeightNormalized);
    sample.volcanicConeWeight = bilinearPacked(&RegionalLandscapeNode::volcanicConeWeightNormalized);
    sample.volcanicCalderaWeight = bilinearPacked(&RegionalLandscapeNode::volcanicCalderaWeightNormalized);
    return sample;
}

// Combines up to 12 partition-of-unity tile samples with exact product-rule East-North gradient and filter attenuation.
[[nodiscard]] inline RegionalLandscapeSample combineRegionalLandscapeTileSamples(
    const RegionalTileBlendSet& blendSet, const std::array<const RegionalLandscapeTileData*, 12U>& tiles,
    double filterAttenuation) noexcept {
    RegionalLandscapeSample combined{};
    if (blendSet.count == 0U || !(filterAttenuation > 0.0)) {
        return combined;
    }

    bool anyActiveTile = false;
    double elevationDelta = 0.0;
    glm::dvec2 gradientEastNorth{0.0, 0.0};
    double constructiveVolcanic = 0.0;
    double fluvialIncision = 0.0;
    double glacialRelief = 0.0;
    double drainageAreaLog = 0.0;
    double bedrockResistance = 0.0;
    double bedrockWeight = 0.0;
    double alluviumDepth = 0.0;
    double talusDepth = 0.0;
    double valleyChannel = 0.0;
    double faultFracture = 0.0;
    double lakeDepth = 0.0;
    double lakeSurfaceWeightSum = 0.0;
    double lakeSurfaceElevationWeightedSum = 0.0;
    double glacialTrough = 0.0;
    double volcanicCone = 0.0;
    double volcanicCaldera = 0.0;

    for (std::uint32_t entryIndex = 0U; entryIndex < blendSet.count; ++entryIndex) {
        const RegionalTileBlendWeight& entry = blendSet.entries[entryIndex];
        const RegionalLandscapeTileData* tilePointer = tiles[entryIndex];
        if (tilePointer == nullptr || tilePointer->uniformZero) {
            bedrockResistance += entry.weight * 0.5;
            continue;
        }
        anyActiveTile = true;
        const SingleTileInterpolatedSample tileSample = sampleSingleRegionalLandscapeTile(*tilePointer, entry);
        elevationDelta += entry.weight * tileSample.elevationDeltaMeters;
        gradientEastNorth += entry.weight * tileSample.gradientEastNorth +
                             tileSample.elevationDeltaMeters * entry.weightGradientEastNorth;
        constructiveVolcanic += entry.weight * tileSample.constructiveVolcanicDeltaMeters;
        fluvialIncision += entry.weight * tileSample.fluvialIncisionDeltaMeters;
        glacialRelief += entry.weight * tileSample.glacialReliefDeltaMeters;
        drainageAreaLog += entry.weight * tileSample.drainageAreaLog;
        bedrockResistance += entry.weight * tileSample.exposedBedrockResistance;
        bedrockWeight += entry.weight * tileSample.exposedBedrockWeight;
        alluviumDepth += entry.weight * tileSample.sedimentAlluviumDepthMeters;
        talusDepth += entry.weight * tileSample.talusDepthMeters;
        valleyChannel += entry.weight * tileSample.valleyChannelWeight;
        faultFracture += entry.weight * tileSample.faultFractureWeight;
        lakeDepth += entry.weight * tileSample.lakeWaterDepthMeters;
        if (tileSample.lakeWetWeight > 1.0e-5) {
            const double weightedLake = entry.weight * tileSample.lakeWetWeight;
            lakeSurfaceWeightSum += weightedLake;
            lakeSurfaceElevationWeightedSum += weightedLake * tileSample.lakeSurfaceElevationMeters;
        }
        glacialTrough += entry.weight * tileSample.glacialTroughWeight;
        volcanicCone += entry.weight * tileSample.volcanicConeWeight;
        volcanicCaldera += entry.weight * tileSample.volcanicCalderaWeight;
    }

    if (!anyActiveTile) {
        return combined;
    }
    const double scaledResistance = 0.5 + filterAttenuation * (bedrockResistance - 0.5);
    const bool hasLakeSurface = lakeSurfaceWeightSum > 1.0e-5;
    const double rawLakeSurfaceElevation =
        hasLakeSurface ? (lakeSurfaceElevationWeightedSum / lakeSurfaceWeightSum) : 0.0;
    // Keep raw equipotential lake surface bitwise unchanged at filterAttenuation >= 1.0; when regional relief fades at
    // coarse filter widths (0 < filterAttenuation < 1), retract lake elevation by (1 - a) * (elevationDelta + depth)
    // so effective depth fades monotonically as a * depth with zero floating water pillars on perched lakes.
    const double attenuatedLakeSurfaceElevation =
        !hasLakeSurface ? 0.0
                        : (filterAttenuation >= 1.0
                               ? rawLakeSurfaceElevation
                               : (rawLakeSurfaceElevation - (1.0 - filterAttenuation) * (elevationDelta + lakeDepth)));
    return RegionalLandscapeSample{
        .elevationDeltaMeters = filterAttenuation * elevationDelta,
        .gradientEastNorth = filterAttenuation * gradientEastNorth,
        .constructiveVolcanicDeltaMeters = filterAttenuation * constructiveVolcanic,
        .fluvialIncisionDeltaMeters = filterAttenuation * fluvialIncision,
        .glacialReliefDeltaMeters = filterAttenuation * glacialRelief,
        .drainageAreaLog = static_cast<float>(filterAttenuation * drainageAreaLog),
        .exposedBedrockResistance = static_cast<float>(std::clamp(scaledResistance, 0.0, 1.0)),
        .exposedBedrockWeight = static_cast<float>(std::clamp(filterAttenuation * bedrockWeight, 0.0, 1.0)),
        .sedimentAlluviumDepthMeters = static_cast<float>(std::max(0.0, filterAttenuation * alluviumDepth)),
        .talusDepthMeters = static_cast<float>(std::max(0.0, filterAttenuation * talusDepth)),
        .valleyChannelWeight = static_cast<float>(std::clamp(filterAttenuation * valleyChannel, 0.0, 1.0)),
        .faultFractureWeight = static_cast<float>(std::clamp(filterAttenuation * faultFracture, 0.0, 1.0)),
        .lakeWaterDepthMeters = static_cast<float>(std::max(0.0, filterAttenuation * lakeDepth)),
        .lakeSurfaceElevationMeters = attenuatedLakeSurfaceElevation,
        .glacialTroughWeight = static_cast<float>(std::clamp(filterAttenuation * glacialTrough, 0.0, 1.0)),
        .volcanicConeWeight = static_cast<float>(std::clamp(filterAttenuation * volcanicCone, 0.0, 1.0)),
        .volcanicCalderaWeight = static_cast<float>(std::clamp(filterAttenuation * volcanicCaldera, 0.0, 1.0)),
        .hasLakeSurface = hasLakeSurface,
        .applied = true,
    };
}

} // namespace derivean::engine::regionalLandscape
