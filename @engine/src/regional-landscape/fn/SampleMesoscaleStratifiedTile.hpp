#pragma once

#include "regional-landscape/fn/InternalBreaklineInterpolation.hpp"
#include "regional-landscape/fn/SampleRegionalLandscapeTile.hpp"
#include "regional-landscape/schema/MesoscaleStratifiedSample.hpp"
#include "regional-landscape/schema/MesoscaleStratifiedTileData.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::engine::regionalLandscape {

// Breakline-preserving 16 m tile evaluator: uses C^1 Catmull-Rom bicubic interpolation on smooth surfaces and switches
// smoothly to contour-aligned piecewise-linear reconstruction across active 3D shear breaklines & stratigraphic bench
// contacts (eliminating Gibbs overshoot/undershoot and spline rounding).
[[nodiscard]] inline MesoscaleStratifiedSample sampleSingleMesoscaleStratifiedTile(
    const MesoscaleStratifiedTileData& tileData, const RegionalTileBlendWeight& blendWeight) noexcept {
    MesoscaleStratifiedSample sample{};
    if (tileData.uniformZero || tileData.nodes.empty() || tileData.gridSide < 4U) {
        return sample;
    }
    const std::uint32_t gridSide = tileData.gridSide;
    const detail::TileCellBilinearStencil stencil =
        detail::resolveTileCellBilinearStencil(gridSide, blendWeight.localGridU, blendWeight.localGridV);

    const auto& nodes = tileData.nodes;
    const std::size_t rowZero = static_cast<std::size_t>(stencil.baseRow) * gridSide;
    const std::size_t rowOne = static_cast<std::size_t>(stencil.baseRow + 1U) * gridSide;
    const MesoscaleStratifiedNode& cornerZeroZero = nodes[rowZero + stencil.baseColumn];
    const MesoscaleStratifiedNode& cornerOneZero = nodes[rowZero + stencil.baseColumn + 1U];
    const MesoscaleStratifiedNode& cornerZeroOne = nodes[rowOne + stencil.baseColumn];
    const MesoscaleStratifiedNode& cornerOneOne = nodes[rowOne + stencil.baseColumn + 1U];

    // Bilinear corner breakline weights guarantee exact C^0 continuity across every grid edge (zero step jumps when
    // transitioning between Catmull-Rom smooth patches and contour-aligned breakline triangles), while 8-neighbor
    // horizon-contact marking in packSolvedMesoscaleTileNodes keeps breaklineWeight == 1.0 across full contact quads.
    const double breaklineZeroZero = unpackMesoscaleUnitByte(cornerZeroZero.breaklineStrengthByte);
    const double breaklineOneZero = unpackMesoscaleUnitByte(cornerOneZero.breaklineStrengthByte);
    const double breaklineZeroOne = unpackMesoscaleUnitByte(cornerZeroOne.breaklineStrengthByte);
    const double breaklineOneOne = unpackMesoscaleUnitByte(cornerOneOne.breaklineStrengthByte);
    const double breaklineWeight =
        std::clamp(stencil.weightZeroZero * breaklineZeroZero + stencil.weightOneZero * breaklineOneZero +
                       stencil.weightZeroOne * breaklineZeroOne + stencil.weightOneOne * breaklineOneOne,
                   0.0, 1.0);
    const double breaklineDerivativeU = (1.0 - stencil.fractionV) * (breaklineOneZero - breaklineZeroZero) +
                                        stencil.fractionV * (breaklineOneOne - breaklineZeroOne);
    const double breaklineDerivativeV = (1.0 - stencil.fractionU) * (breaklineZeroOne - breaklineZeroZero) +
                                        stencil.fractionU * (breaklineOneOne - breaklineOneZero);
    const bool allCornersFullBreakline =
        cornerZeroZero.breaklineStrengthByte == 255U && cornerOneZero.breaklineStrengthByte == 255U &&
        cornerZeroOne.breaklineStrengthByte == 255U && cornerOneOne.breaklineStrengthByte == 255U;

    const detail::BreaklineTriangulatedValue sharpSample = detail::evaluateContourAlignedQuadElevation(
        static_cast<double>(cornerZeroZero.mesoscaleElevationDeltaMeters),
        static_cast<double>(cornerOneZero.mesoscaleElevationDeltaMeters),
        static_cast<double>(cornerZeroOne.mesoscaleElevationDeltaMeters),
        static_cast<double>(cornerOneOne.mesoscaleElevationDeltaMeters), stencil.fractionU, stencil.fractionV);

    double resolvedElevation = sharpSample.value;
    double resolvedDerivativeU = sharpSample.derivativeU;
    double resolvedDerivativeV = sharpSample.derivativeV;

    if (!allCornersFullBreakline) {
        std::array<double, 4U> weightsU{};
        std::array<double, 4U> derivativesU{};
        std::array<double, 4U> weightsV{};
        std::array<double, 4U> derivativesV{};
        detail::evaluateCatmullRomWeightsAndDerivatives(stencil.fractionU, weightsU, derivativesU);
        detail::evaluateCatmullRomWeightsAndDerivatives(stencil.fractionV, weightsV, derivativesV);

        double bicubicValue = 0.0;
        double derivativeWithGridU = 0.0;
        double derivativeWithGridV = 0.0;
        for (std::uint32_t offsetV = 0U; offsetV < 4U; ++offsetV) {
            const std::size_t rowBase = static_cast<std::size_t>(stencil.baseRow + offsetV - 1U) * gridSide;
            double rowValue = 0.0;
            double rowDerivativeU = 0.0;
            for (std::uint32_t offsetU = 0U; offsetU < 4U; ++offsetU) {
                const double nodeDelta =
                    static_cast<double>(nodes[rowBase + static_cast<std::size_t>(stencil.baseColumn + offsetU - 1U)]
                                            .mesoscaleElevationDeltaMeters);
                rowValue += weightsU[offsetU] * nodeDelta;
                rowDerivativeU += derivativesU[offsetU] * nodeDelta;
            }
            bicubicValue += weightsV[offsetV] * rowValue;
            derivativeWithGridU += weightsV[offsetV] * rowDerivativeU;
            derivativeWithGridV += derivativesV[offsetV] * rowValue;
        }
        const double sharpMinusBicubic = sharpSample.value - bicubicValue;
        resolvedElevation = bicubicValue + breaklineWeight * sharpMinusBicubic;
        resolvedDerivativeU = derivativeWithGridU + breaklineWeight * (sharpSample.derivativeU - derivativeWithGridU) +
                              breaklineDerivativeU * sharpMinusBicubic;
        resolvedDerivativeV = derivativeWithGridV + breaklineWeight * (sharpSample.derivativeV - derivativeWithGridV) +
                              breaklineDerivativeV * sharpMinusBicubic;
    }

    const auto bilinearFloat = [&](auto memberPointer) noexcept -> double {
        return stencil.weightZeroZero * static_cast<double>(cornerZeroZero.*memberPointer) +
               stencil.weightOneZero * static_cast<double>(cornerOneZero.*memberPointer) +
               stencil.weightZeroOne * static_cast<double>(cornerZeroOne.*memberPointer) +
               stencil.weightOneOne * static_cast<double>(cornerOneOne.*memberPointer);
    };
    const auto bilinearByte = [&](auto memberPointer) noexcept -> float {
        return static_cast<float>(stencil.weightZeroZero * unpackMesoscaleUnitByte(cornerZeroZero.*memberPointer) +
                                  stencil.weightOneZero * unpackMesoscaleUnitByte(cornerOneZero.*memberPointer) +
                                  stencil.weightZeroOne * unpackMesoscaleUnitByte(cornerZeroOne.*memberPointer) +
                                  stencil.weightOneOne * unpackMesoscaleUnitByte(cornerOneOne.*memberPointer));
    };
    const auto bilinearSpecies = [&](std::size_t slot) noexcept -> float {
        return static_cast<float>(
            stencil.weightZeroZero * unpackMesoscaleUnitByte(cornerZeroZero.exposedSpeciesFractionBytes[slot]) +
            stencil.weightOneZero * unpackMesoscaleUnitByte(cornerOneZero.exposedSpeciesFractionBytes[slot]) +
            stencil.weightZeroOne * unpackMesoscaleUnitByte(cornerZeroOne.exposedSpeciesFractionBytes[slot]) +
            stencil.weightOneOne * unpackMesoscaleUnitByte(cornerOneOne.exposedSpeciesFractionBytes[slot]));
    };

    const MesoscaleStratifiedNode& nearestCorner = (stencil.fractionV < 0.5)
                                                       ? ((stencil.fractionU < 0.5) ? cornerZeroZero : cornerOneZero)
                                                       : ((stencil.fractionU < 0.5) ? cornerZeroOne : cornerOneOne);
    const double seepageDischarge = bilinearFloat(&MesoscaleStratifiedNode::seepageFaceDischargeCubicMetersPerSecond);
    const std::uint32_t combinedCornerFlagsMask =
        static_cast<std::uint32_t>(cornerZeroZero.flagsMask) | static_cast<std::uint32_t>(cornerOneZero.flagsMask) |
        static_cast<std::uint32_t>(cornerZeroOne.flagsMask) | static_cast<std::uint32_t>(cornerOneOne.flagsMask);
    const bool anyCornerOutcropSeepage =
        (combinedCornerFlagsMask & static_cast<std::uint32_t>(mesoscaleNodeFlagActiveOutcropSeepage)) != 0U;

    sample.elevationDeltaMeters = resolvedElevation;
    sample.gradientEastNorth = resolvedDerivativeU * blendWeight.localGridUGradientEastNorth +
                               resolvedDerivativeV * blendWeight.localGridVGradientEastNorth;
    sample.exposedStratigraphicHorizonIndex = nearestCorner.exposedHorizonIndex;
    sample.exposedHorizonMaficSilicateFraction = bilinearSpecies(0U);
    sample.exposedHorizonFelsicSilicateFraction = bilinearSpecies(1U);
    sample.exposedHorizonCoarseClasticFraction = bilinearSpecies(2U);
    sample.exposedHorizonFineClasticFraction = bilinearSpecies(3U);
    sample.exposedHorizonCarbonateFraction = bilinearSpecies(4U);
    sample.exposedHorizonEvaporiteFraction = bilinearSpecies(5U);
    sample.exposedHorizonSurfaceIronFraction = bilinearSpecies(6U);
    sample.exposedHorizonPorosityFraction = bilinearByte(&MesoscaleStratifiedNode::exposedPorosityByte);
    sample.exposedHorizonCementationFraction = bilinearByte(&MesoscaleStratifiedNode::exposedCementationByte);
    sample.exposedHorizonBrittleDamageFraction = bilinearByte(&MesoscaleStratifiedNode::exposedBrittleDamageByte);
    sample.exposedHorizonCompetenceFraction = bilinearByte(&MesoscaleStratifiedNode::exposedCompetenceByte);
    sample.subsurfaceFluidTableHeadMeters = bilinearFloat(&MesoscaleStratifiedNode::subsurfaceFluidTableHeadMeters);
    sample.subsurfaceSaturatedThicknessMeters =
        static_cast<float>(std::max(0.0, bilinearFloat(&MesoscaleStratifiedNode::subsurfaceSaturatedThicknessMeters)));
    sample.seepageFaceDischargeCubicMetersPerSecond = static_cast<float>(std::max(0.0, seepageDischarge));
    sample.seepageFaceWetnessWeight = bilinearByte(&MesoscaleStratifiedNode::seepageFaceWetnessByte);
    sample.breaklineSharpnessWeight = static_cast<float>(breaklineWeight);
    sample.hasActiveOutcropSeepage = anyCornerOutcropSeepage && seepageDischarge > 1.0e-12;
    sample.applied = true;
    return sample;
}

[[nodiscard]] inline MesoscaleStratifiedSample combineMesoscaleStratifiedTileSamples(
    const RegionalTileBlendSet& blendSet, const std::array<const MesoscaleStratifiedTileData*, 12U>& tiles,
    double handoffWeight, const glm::dvec2& handoffGradientEastNorth = {0.0, 0.0}) noexcept {
    MesoscaleStratifiedSample combined{};
    if (blendSet.count == 0U || !(handoffWeight > 0.0)) {
        return combined;
    }

    double activeWeightSum = 0.0;
    double dominantTileWeight = -1.0;
    double elevationDelta = 0.0;
    glm::dvec2 gradientEastNorth{0.0, 0.0};
    std::array<double, 7U> speciesSums{};
    double porositySum = 0.0;
    double cementationSum = 0.0;
    double brittleDamageSum = 0.0;
    double competenceSum = 0.0;
    double headSum = 0.0;
    double saturatedThicknessSum = 0.0;
    double seepageDischargeSum = 0.0;
    double seepageWetnessSum = 0.0;
    double breaklineSum = 0.0;
    bool anyActiveOutcropSeepage = false;

    for (std::uint32_t entryIndex = 0U; entryIndex < blendSet.count; ++entryIndex) {
        const RegionalTileBlendWeight& entry = blendSet.entries[entryIndex];
        const MesoscaleStratifiedTileData* tilePointer = tiles[entryIndex];
        if (tilePointer == nullptr || tilePointer->uniformZero) {
            continue;
        }
        activeWeightSum += entry.weight;
        const MesoscaleStratifiedSample tileSample = sampleSingleMesoscaleStratifiedTile(*tilePointer, entry);
        elevationDelta += entry.weight * tileSample.elevationDeltaMeters;
        gradientEastNorth += entry.weight * tileSample.gradientEastNorth +
                             tileSample.elevationDeltaMeters * entry.weightGradientEastNorth;
        speciesSums[0U] += entry.weight * tileSample.exposedHorizonMaficSilicateFraction;
        speciesSums[1U] += entry.weight * tileSample.exposedHorizonFelsicSilicateFraction;
        speciesSums[2U] += entry.weight * tileSample.exposedHorizonCoarseClasticFraction;
        speciesSums[3U] += entry.weight * tileSample.exposedHorizonFineClasticFraction;
        speciesSums[4U] += entry.weight * tileSample.exposedHorizonCarbonateFraction;
        speciesSums[5U] += entry.weight * tileSample.exposedHorizonEvaporiteFraction;
        speciesSums[6U] += entry.weight * tileSample.exposedHorizonSurfaceIronFraction;
        porositySum += entry.weight * tileSample.exposedHorizonPorosityFraction;
        cementationSum += entry.weight * tileSample.exposedHorizonCementationFraction;
        brittleDamageSum += entry.weight * tileSample.exposedHorizonBrittleDamageFraction;
        competenceSum += entry.weight * tileSample.exposedHorizonCompetenceFraction;
        headSum += entry.weight * tileSample.subsurfaceFluidTableHeadMeters;
        saturatedThicknessSum += entry.weight * tileSample.subsurfaceSaturatedThicknessMeters;
        seepageDischargeSum += entry.weight * tileSample.seepageFaceDischargeCubicMetersPerSecond;
        seepageWetnessSum += entry.weight * tileSample.seepageFaceWetnessWeight;
        breaklineSum += entry.weight * tileSample.breaklineSharpnessWeight;
        anyActiveOutcropSeepage = anyActiveOutcropSeepage || tileSample.hasActiveOutcropSeepage;
        if (entry.weight > dominantTileWeight) {
            dominantTileWeight = entry.weight;
            combined.exposedStratigraphicHorizonIndex = tileSample.exposedStratigraphicHorizonIndex;
        }
    }

    if (!(activeWeightSum > 1.0e-12)) {
        return MesoscaleStratifiedSample{};
    }
    const double inverseActiveWeight = 1.0 / activeWeightSum;
    const auto normalizeUnitFloat = [](double value) noexcept -> float {
        return static_cast<float>(std::clamp(value, 0.0, 1.0));
    };
    combined.elevationDeltaMeters = handoffWeight * elevationDelta;
    combined.gradientEastNorth = handoffWeight * gradientEastNorth + elevationDelta * handoffGradientEastNorth;
    combined.exposedHorizonMaficSilicateFraction = static_cast<float>(speciesSums[0U] * inverseActiveWeight);
    combined.exposedHorizonFelsicSilicateFraction = static_cast<float>(speciesSums[1U] * inverseActiveWeight);
    combined.exposedHorizonCoarseClasticFraction = static_cast<float>(speciesSums[2U] * inverseActiveWeight);
    combined.exposedHorizonFineClasticFraction = static_cast<float>(speciesSums[3U] * inverseActiveWeight);
    combined.exposedHorizonCarbonateFraction = static_cast<float>(speciesSums[4U] * inverseActiveWeight);
    combined.exposedHorizonEvaporiteFraction = static_cast<float>(speciesSums[5U] * inverseActiveWeight);
    combined.exposedHorizonSurfaceIronFraction = static_cast<float>(speciesSums[6U] * inverseActiveWeight);
    combined.exposedHorizonPorosityFraction = normalizeUnitFloat(porositySum * inverseActiveWeight);
    combined.exposedHorizonCementationFraction = normalizeUnitFloat(cementationSum * inverseActiveWeight);
    combined.exposedHorizonBrittleDamageFraction = normalizeUnitFloat(brittleDamageSum * inverseActiveWeight);
    combined.exposedHorizonCompetenceFraction = normalizeUnitFloat(competenceSum * inverseActiveWeight);
    combined.subsurfaceFluidTableHeadMeters = headSum * inverseActiveWeight;
    combined.subsurfaceSaturatedThicknessMeters =
        static_cast<float>(std::max(0.0, handoffWeight * saturatedThicknessSum * inverseActiveWeight));
    combined.seepageFaceDischargeCubicMetersPerSecond =
        static_cast<float>(std::max(0.0, handoffWeight * seepageDischargeSum * inverseActiveWeight));
    combined.seepageFaceWetnessWeight = normalizeUnitFloat(handoffWeight * seepageWetnessSum * inverseActiveWeight);
    combined.breaklineSharpnessWeight = normalizeUnitFloat(handoffWeight * breaklineSum * inverseActiveWeight);
    combined.hasActiveOutcropSeepage =
        anyActiveOutcropSeepage && combined.seepageFaceDischargeCubicMetersPerSecond > 1.0e-12f;
    combined.applied = true;
    return combined;
}

} // namespace derivean::engine::regionalLandscape
