// Cohesive regional-crust tile sampler (~265 lines): Fritsch & Carlson (1980) monotone cubic Hermite elevation
// reconstruction, crisp fluid/thermal shoreline masks, Stage C outcrop micro-relief, and optional 3D overhang cavities.
#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateStageCOutcropMicroRelief.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Fritsch & Carlson (1980) / Brodlie weighted harmonic-mean slope limiter for uniform-grid monotone cubic Hermite
// interpolation: globally C^1 across cell boundaries, third-order smooth on gentle terrain, strictly bounded inside
// [min(value1, value2), max(value1, value2)] with ZERO Gibbs ringing, overshoot, or cliff-edge plasticine rounding.
[[nodiscard]] inline float computeMonotoneHermiteTangent(float leftDelta, float rightDelta) noexcept {
    if (!((leftDelta > 0.0f && rightDelta > 0.0f) || (leftDelta < 0.0f && rightDelta < 0.0f))) {
        return 0.0f;
    }
    return (2.0f * leftDelta * rightDelta) / (leftDelta + rightDelta);
}

[[nodiscard]] inline float evaluateMonotoneCubicHermiteWithBasis(float value0, float value1, float value2, float value3,
                                                                 float basis00, float basis10, float basis01,
                                                                 float basis11) noexcept {
    const float delta1 = value2 - value1;
    if (delta1 == 0.0f) {
        return value1;
    }
    const float tangent1 = computeMonotoneHermiteTangent(value1 - value0, delta1);
    const float tangent2 = computeMonotoneHermiteTangent(delta1, value3 - value2);
    return basis00 * value1 + basis10 * tangent1 + basis01 * value2 + basis11 * tangent2;
}

[[nodiscard]] inline float evaluateMonotoneCubicHermiteKernel(float value0, float value1, float value2, float value3,
                                                              float fraction) noexcept {
    const float clampedFraction = std::clamp(fraction, 0.0f, 1.0f);
    const float fractionSquared = clampedFraction * clampedFraction;
    const float fractionCubed = fractionSquared * clampedFraction;
    return evaluateMonotoneCubicHermiteWithBasis(
        value0, value1, value2, value3, 2.0f * fractionCubed - 3.0f * fractionSquared + 1.0f,
        fractionCubed - 2.0f * fractionSquared + clampedFraction, -2.0f * fractionCubed + 3.0f * fractionSquared,
        fractionCubed - fractionSquared);
}

[[nodiscard]] inline float sampleMonotoneBicubicGrid(const std::vector<float>& grid, int baseX, int baseY,
                                                     float fractionX, float fractionY) noexcept {
    constexpr int side = static_cast<int>(regionalTileTotalSideCells);
    constexpr int maximumIndex = side - 1;
    const std::size_t column0 = static_cast<std::size_t>(std::clamp(baseX - 1, 0, maximumIndex));
    const std::size_t column1 = static_cast<std::size_t>(std::clamp(baseX, 0, maximumIndex));
    const std::size_t column2 = static_cast<std::size_t>(std::clamp(baseX + 1, 0, maximumIndex));
    const std::size_t column3 = static_cast<std::size_t>(std::clamp(baseX + 2, 0, maximumIndex));

    const float clampedX = std::clamp(fractionX, 0.0f, 1.0f);
    const float fractionXSquared = clampedX * clampedX;
    const float fractionXCubed = fractionXSquared * clampedX;
    const float basisX00 = 2.0f * fractionXCubed - 3.0f * fractionXSquared + 1.0f;
    const float basisX10 = fractionXCubed - 2.0f * fractionXSquared + clampedX;
    const float basisX01 = -2.0f * fractionXCubed + 3.0f * fractionXSquared;
    const float basisX11 = fractionXCubed - fractionXSquared;

    const float* const rawData = grid.data();
    std::array<float, 4U> rowValues{};
    for (int offsetY = -1; offsetY <= 2; ++offsetY) {
        const float* const rowPointer =
            rawData + static_cast<std::size_t>(std::clamp(baseY + offsetY, 0, maximumIndex)) * side;
        rowValues[static_cast<std::size_t>(offsetY + 1)] =
            evaluateMonotoneCubicHermiteWithBasis(rowPointer[column0], rowPointer[column1], rowPointer[column2],
                                                  rowPointer[column3], basisX00, basisX10, basisX01, basisX11);
    }
    return evaluateMonotoneCubicHermiteKernel(rowValues[0U], rowValues[1U], rowValues[2U], rowValues[3U], fractionY);
}

// Fast O(1) continuous readout from a solved 304 x 304 Stage A, Stage B, or Stage C tile at exact face coordinates
// (u, v). Uses Fritsch-Carlson (1980) edge-preserving monotone bicubic Hermite interpolation for elevation (zero Gibbs
// ringing across steep bedrock cliff lips, fault ridges, cooling fissures, crater rims, and solidified levees) and
// positivity-preserving bilinear interpolation for damage, granular regolith, exhumation, competence, crust, and fluid.
[[nodiscard]] inline RegionalCrustTileSample sampleRegionalCrustTile(const RegionalCrustTile& tile, double coordinateU,
                                                                     double coordinateV) noexcept {
    RegionalCrustTileSample sample{};
    if (tile.faceGridResolution == 0U || tile.elevationMeters.size() != regionalTileTotalCellCount) {
        return sample;
    }
    sample.valid = true;
    sample.isTriviallyFlat = tile.isTriviallyFlat;
    if (tile.isTriviallyFlat) {
        sample.elevationMeters = static_cast<double>(tile.minimumElevationMeters);
        return sample;
    }

    const double coreDouble = static_cast<double>(tile.coreSideCells);
    const double haloDouble = static_cast<double>(tile.haloCells);
    const double scaledU = 0.5 * (coordinateU + 1.0) * static_cast<double>(tile.faceGridResolution);
    const double scaledV = 0.5 * (coordinateV + 1.0) * static_cast<double>(tile.faceGridResolution);
    const double localGridX = (scaledU - static_cast<double>(tile.key.tileX)) * coreDouble + haloDouble - 0.5;
    const double localGridY = (scaledV - static_cast<double>(tile.key.tileY)) * coreDouble + haloDouble - 0.5;

    constexpr int side = static_cast<int>(regionalTileTotalSideCells);
    constexpr int maxIndex = side - 1;
    const int baseX = static_cast<int>(std::floor(localGridX));
    const int baseY = static_cast<int>(std::floor(localGridY));
    const float fractionX = static_cast<float>(localGridX - static_cast<double>(baseX));
    const float fractionY = static_cast<float>(localGridY - static_cast<double>(baseY));

    sample.elevationMeters =
        static_cast<double>(sampleMonotoneBicubicGrid(tile.elevationMeters, baseX, baseY, fractionX, fractionY));

    const int clampedX0 = std::clamp(baseX, 0, maxIndex);
    const int clampedY0 = std::clamp(baseY, 0, maxIndex);
    const int clampedX1 = std::min(clampedX0 + 1, maxIndex);
    const int clampedY1 = std::min(clampedY0 + 1, maxIndex);
    const float clampedFractionX = std::clamp(fractionX, 0.0f, 1.0f);
    const float clampedFractionY = std::clamp(fractionY, 0.0f, 1.0f);
    const std::size_t row0 = static_cast<std::size_t>(clampedY0) * side;
    const std::size_t row1 = static_cast<std::size_t>(clampedY1) * side;
    const std::size_t index00 = row0 + static_cast<std::size_t>(clampedX0);
    const std::size_t index10 = row0 + static_cast<std::size_t>(clampedX1);
    const std::size_t index01 = row1 + static_cast<std::size_t>(clampedX0);
    const std::size_t index11 = row1 + static_cast<std::size_t>(clampedX1);
    const float weight00 = (1.0f - clampedFractionX) * (1.0f - clampedFractionY);
    const float weight10 = clampedFractionX * (1.0f - clampedFractionY);
    const float weight01 = (1.0f - clampedFractionX) * clampedFractionY;
    const float weight11 = clampedFractionX * clampedFractionY;

    const auto bilinearRead = [&](const std::vector<float>& grid) noexcept {
        return weight00 * grid[index00] + weight10 * grid[index10] + weight01 * grid[index01] +
               weight11 * grid[index11];
    };
    sample.rockDamage = std::clamp(bilinearRead(tile.rockDamage), 0.0f, 1.0f);
    if (tile.hasImpactBreccia && tile.impactBrecciaDamage.size() == regionalTileTotalCellCount) {
        sample.impactBrecciaDamage = std::clamp(bilinearRead(tile.impactBrecciaDamage), 0.0f, 1.0f);
    }
    sample.granularThicknessMeters = std::max(0.0f, bilinearRead(tile.granularThicknessMeters));
    sample.exhumationDepthMeters = std::max(0.0f, bilinearRead(tile.exhumationDepthMeters));
    sample.caprockCompetence = std::clamp(bilinearRead(tile.caprockCompetence), 0.10f, 1.0f);
    if (tile.hasAnyEjecta) {
        sample.ejectaOpacity = std::clamp(bilinearRead(tile.ejectaOpacity), 0.0f, 1.0f);
        sample.ejectaExhumationDepthMeters = std::max(0.0f, bilinearRead(tile.ejectaExhumationDepthMeters));
    }
    if (tile.hasQuenchedCrust && tile.quenchedCrustFraction.size() == regionalTileTotalCellCount) {
        sample.quenchedCrustFraction = std::clamp(bilinearRead(tile.quenchedCrustFraction), 0.0f, 1.0f);
    }
    const bool hasMobileFluidGrid =
        tile.hasMobileFluid && tile.emplacedFluidThicknessMeters.size() == regionalTileTotalCellCount;
    if (hasMobileFluidGrid) {
        sample.mobileFluidThicknessMeters = std::max(0.0f, bilinearRead(tile.emplacedFluidThicknessMeters));
    }
    if (tile.hasActiveFluidConduit && tile.radiantTemperatureOverrideKelvin.size() == regionalTileTotalCellCount) {
        if (hasMobileFluidGrid) {
            constexpr float shorelineDryThresholdMeters = 0.005f;
            constexpr float shorelineFullLiquidMeters = 0.08f;
            if (sample.mobileFluidThicknessMeters > shorelineDryThresholdMeters) {
                const auto& fluidGrid = tile.emplacedFluidThicknessMeters;
                const auto& radiantGrid = tile.radiantTemperatureOverrideKelvin;
                float wetWeightSum = 0.0f;
                float wetTemperatureSum = 0.0f;
                const auto accumulateWetCorner = [&](std::size_t cornerIndex, float cornerWeight) noexcept {
                    if (fluidGrid[cornerIndex] > shorelineDryThresholdMeters) {
                        wetWeightSum += cornerWeight;
                        wetTemperatureSum += cornerWeight * std::max(0.0f, radiantGrid[cornerIndex]);
                    }
                };
                accumulateWetCorner(index00, weight00);
                accumulateWetCorner(index10, weight10);
                accumulateWetCorner(index01, weight01);
                accumulateWetCorner(index11, weight11);
                if (wetWeightSum > 1.0e-6f) {
                    const float wetTemperatureKelvin = wetTemperatureSum / wetWeightSum;
                    const float depthGate = smoothRampZeroOne(sample.mobileFluidThicknessMeters,
                                                              shorelineDryThresholdMeters, shorelineFullLiquidMeters);
                    const float occupancyGate = smoothRampZeroOne(wetWeightSum, 0.42f, 0.62f);
                    sample.radiantTemperatureOverrideKelvin = wetTemperatureKelvin * depthGate * occupancyGate;
                }
            }
        } else {
            sample.radiantTemperatureOverrideKelvin =
                std::max(0.0f, bilinearRead(tile.radiantTemperatureOverrideKelvin));
        }
    }
    if (tile.key.stage == RegionalCrustTileStage::StageCOutcrop) {
        applyStageCSubMeterOutcropDetail(tile, scaledU, scaledV, sample);
        if (tile.hasOverhangCavities) [[unlikely]] {
            if (tile.overhangCeilingElevationMeters.size() == regionalTileTotalCellCount &&
                tile.overhangFloorElevationMeters.size() == regionalTileTotalCellCount &&
                tile.overhangRoofElevationMeters.size() == regionalTileTotalCellCount) {
                const int nearestX = std::clamp(baseX + (fractionX >= 0.5f ? 1 : 0), 0, maxIndex);
                const int nearestY = std::clamp(baseY + (fractionY >= 0.5f ? 1 : 0), 0, maxIndex);
                const std::size_t nearestIndex =
                    static_cast<std::size_t>(nearestY) * side + static_cast<std::size_t>(nearestX);
                const float ceilingMeters = tile.overhangCeilingElevationMeters[nearestIndex];
                const float floorMeters = tile.overhangFloorElevationMeters[nearestIndex];
                if (ceilingMeters > floorMeters) {
                    sample.hasOverhangGap = true;
                    sample.overhangFloorElevationMeters = floorMeters;
                    sample.overhangCeilingElevationMeters = ceilingMeters;
                    sample.overhangRoofElevationMeters = tile.overhangRoofElevationMeters[nearestIndex];
                }
            }
        }
    }
    return sample;
}

[[nodiscard]] inline RegionalCrustTileSample blendRegionalCrustTileSamples(const RegionalCrustTileSample& first,
                                                                           const RegionalCrustTileSample& second,
                                                                           double secondWeight) noexcept {
    const double weightB = std::clamp(secondWeight, 0.0, 1.0);
    const double weightA = 1.0 - weightB;
    const float floatA = static_cast<float>(weightA);
    const float floatB = static_cast<float>(weightB);
    bool blendedHasOverhang = false;
    float blendedFloorMeters = 0.0f;
    float blendedCeilingMeters = 0.0f;
    float blendedRoofMeters = 0.0f;
    if (first.hasOverhangGap && second.hasOverhangGap) {
        blendedHasOverhang = true;
        blendedFloorMeters = floatA * first.overhangFloorElevationMeters + floatB * second.overhangFloorElevationMeters;
        blendedCeilingMeters =
            floatA * first.overhangCeilingElevationMeters + floatB * second.overhangCeilingElevationMeters;
        blendedRoofMeters = floatA * first.overhangRoofElevationMeters + floatB * second.overhangRoofElevationMeters;
    } else if (first.hasOverhangGap && weightB < 0.15) {
        blendedHasOverhang = true;
        blendedFloorMeters = first.overhangFloorElevationMeters;
        blendedCeilingMeters = first.overhangCeilingElevationMeters;
        blendedRoofMeters = first.overhangRoofElevationMeters;
    } else if (second.hasOverhangGap && weightB > 0.85) {
        blendedHasOverhang = true;
        blendedFloorMeters = second.overhangFloorElevationMeters;
        blendedCeilingMeters = second.overhangCeilingElevationMeters;
        blendedRoofMeters = second.overhangRoofElevationMeters;
    }
    return RegionalCrustTileSample{
        .elevationMeters = weightA * first.elevationMeters + weightB * second.elevationMeters,
        .rockDamage = floatA * first.rockDamage + floatB * second.rockDamage,
        .impactBrecciaDamage = floatA * first.impactBrecciaDamage + floatB * second.impactBrecciaDamage,
        .granularThicknessMeters = floatA * first.granularThicknessMeters + floatB * second.granularThicknessMeters,
        .exhumationDepthMeters = floatA * first.exhumationDepthMeters + floatB * second.exhumationDepthMeters,
        .caprockCompetence = floatA * first.caprockCompetence + floatB * second.caprockCompetence,
        .ejectaOpacity = floatA * first.ejectaOpacity + floatB * second.ejectaOpacity,
        .ejectaExhumationDepthMeters =
            floatA * first.ejectaExhumationDepthMeters + floatB * second.ejectaExhumationDepthMeters,
        .quenchedCrustFraction = floatA * first.quenchedCrustFraction + floatB * second.quenchedCrustFraction,
        .mobileFluidThicknessMeters =
            floatA * first.mobileFluidThicknessMeters + floatB * second.mobileFluidThicknessMeters,
        .radiantTemperatureOverrideKelvin =
            floatA * first.radiantTemperatureOverrideKelvin + floatB * second.radiantTemperatureOverrideKelvin,
        .overhangFloorElevationMeters = blendedFloorMeters,
        .overhangCeilingElevationMeters = blendedCeilingMeters,
        .overhangRoofElevationMeters = blendedRoofMeters,
        .hasOverhangGap = blendedHasOverhang && (blendedCeilingMeters > blendedFloorMeters),
        .valid = first.valid || second.valid,
        .isTriviallyFlat = first.isTriviallyFlat && second.isTriviallyFlat,
    };
}

} // namespace derivean::engine::regionalCrustCascade
