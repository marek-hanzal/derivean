#pragma once

#include "tectonic-relief/constant/TectonicReliefConstants.hpp"
#include "tectonic-relief/fn/EvaluateFaultLandforms.hpp"
#include "tectonic-relief/fn/EvaluateVolcanicEdifice.hpp"
#include "tectonic-relief/fn/SphericalNoiseField.hpp"
#include "tectonic-relief/schema/PlanetaryTectonicRelief.hpp"
#include "tectonic-relief/schema/TectonicReliefSample.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::tectonicRelief {

// Evaluates C^1 seamless world-space multi-scale tectonic relief (200 km -> 10 km -> 50 m -> 9.5 m)
// in O(1) with zero heap allocations and zero Voronoi-triangle edge seams.
[[nodiscard]] inline TectonicReliefSample evaluateTectonicReliefDetail(
    const PlanetaryTectonicRelief& relief, const glm::dvec3& surfaceDirection,
    const std::array<std::uint32_t, 3>& vertexCellIndices, const std::array<double, 3>& barycentricWeights) noexcept {
    TectonicReliefSample sample{};
    if (!relief.hasActiveRelief || relief.columns.empty()) {
        return sample;
    }

    const std::size_t columnCount = relief.columns.size();
    if (vertexCellIndices[0] >= columnCount || vertexCellIndices[1] >= columnCount ||
        vertexCellIndices[2] >= columnCount) {
        return sample;
    }

    // Cubic C^1 smoothstep barycentric weights vanish with zero normal derivative across every Delaunay edge.
    const double rawSmooth0 = evaluateSmoothstepUnit(barycentricWeights[0]);
    const double rawSmooth1 = evaluateSmoothstepUnit(barycentricWeights[1]);
    const double rawSmooth2 = evaluateSmoothstepUnit(barycentricWeights[2]);
    const double smoothSum = rawSmooth0 + rawSmooth1 + rawSmooth2;
    const double inverseSmoothSum = smoothSum > 1.0e-12 ? (1.0 / smoothSum) : (1.0 / 3.0);
    const std::array<double, 3> smoothWeights{
        rawSmooth0 * inverseSmoothSum,
        rawSmooth1 * inverseSmoothSum,
        rawSmooth2 * inverseSmoothSum,
    };

    const auto& firstColumn = relief.columns[vertexCellIndices[0]];
    const auto& secondColumn = relief.columns[vertexCellIndices[1]];
    const auto& thirdColumn = relief.columns[vertexCellIndices[2]];

    const double blendedDuneAmplitudeMeters = smoothWeights[0] * firstColumn.solidCrustDuneAmplitudeMeters +
                                              smoothWeights[1] * secondColumn.solidCrustDuneAmplitudeMeters +
                                              smoothWeights[2] * thirdColumn.solidCrustDuneAmplitudeMeters;
    const double blendedBasaltFactor = smoothWeights[0] * firstColumn.basaltCompositionFactor +
                                       smoothWeights[1] * secondColumn.basaltCompositionFactor +
                                       smoothWeights[2] * thirdColumn.basaltCompositionFactor;

    const bool hasAnyTectonicActivity =
        firstColumn.thrustIntensity > 0.0 || secondColumn.thrustIntensity > 0.0 || thirdColumn.thrustIntensity > 0.0 ||
        firstColumn.riftIntensity > 0.0 || secondColumn.riftIntensity > 0.0 || thirdColumn.riftIntensity > 0.0 ||
        firstColumn.strikeSlipIntensity > 0.0 || secondColumn.strikeSlipIntensity > 0.0 ||
        thirdColumn.strikeSlipIntensity > 0.0 || firstColumn.relictReliefIntensity != 0.0 ||
        secondColumn.relictReliefIntensity != 0.0 || thirdColumn.relictReliefIntensity != 0.0;
    const bool hasAnyVolcanoes = firstColumn.volcanicEdificeHeightMeters > 0.0 ||
                                 secondColumn.volcanicEdificeHeightMeters > 0.0 ||
                                 thirdColumn.volcanicEdificeHeightMeters > 0.0;

    // Fast path for pure active molten magma oceans where solid-crust detail is zero.
    if (!(blendedDuneAmplitudeMeters > 1.0e-4) && !hasAnyTectonicActivity && !hasAnyVolcanoes) {
        return sample;
    }

    const glm::dvec3 worldPositionMeters = surfaceDirection * relief.planetRadiusMeters;
    const auto baseSeedSalt = static_cast<std::uint32_t>(relief.detailSeed ^ (relief.detailSeed >> 32U));

    double totalElevationOffsetMeters = 0.0;
    double totalAlbedoContrast = 0.0;
    float maximumScoriaDarkening = 0.0f;
    float maximumCalderaTemperatureKelvin = 0.0f;

    // Shared 2.6 km world-space octave drives BOTH quiet-plain basalt plateaus and alpine massif spurs/bends.
    const double regionalNoiseSample =
        (blendedDuneAmplitudeMeters > 1.0e-4 || hasAnyTectonicActivity)
            ? evaluateGradientNoise3D(worldPositionMeters, 1.0 / regionalSharedReliefWavelengthMeters,
                                      baseSeedSalt ^ 0x0915U)
            : 0.0;

    // 1. Shared seamless 3D world-space solidified magma-ocean basaltic dunes & rocky outcrops.
    if (blendedDuneAmplitudeMeters > 1.0e-4) {
        const BasaltDuneSample duneSample = evaluateSolidifiedBasaltDunes(
            worldPositionMeters, regionalNoiseSample, blendedDuneAmplitudeMeters, blendedBasaltFactor, baseSeedSalt);
        totalElevationOffsetMeters += duneSample.elevationOffsetMeters;
        totalAlbedoContrast += 0.35 * duneSample.normalizedCrestFactor;
    }

    // 2. Macro-to-meso Anderson fault mountain belts, rifts, shear corridors, and fossil relief.
    if (hasAnyTectonicActivity) {
        const double macroNoiseSample =
            evaluateGradientNoise3D(worldPositionMeters, 1.0 / macroStrikeWarpWavelengthMeters, baseSeedSalt ^ 0x2468U);
        const double macroStrikeWarpMeters =
            macroStrikeWarpAmplitudeMeters * macroNoiseSample + regionalStrikeWarpAmplitudeMeters * regionalNoiseSample;
        const double strikeEnvelope = 0.65 * macroNoiseSample + 0.35 * regionalNoiseSample;
        const double regionalMassifRidge = convertGradientToZeroMeanRidge(regionalNoiseSample);
        const double alpineCragNoise = convertGradientToZeroMeanRidge(
            evaluateGradientNoise3D(worldPositionMeters, 1.0 / mesoAlpineCragWavelengthMeters, baseSeedSalt ^ 0x8CE2U));

        std::size_t dominantIndex = 0U;
        if (smoothWeights[1] > smoothWeights[dominantIndex]) {
            dominantIndex = 1U;
        }
        if (smoothWeights[2] > smoothWeights[dominantIndex]) {
            dominantIndex = 2U;
        }

        double overhangFloorDropFromTopMeters = 0.0;
        double overhangCeilingDropFromTopMeters = 0.0;
        for (std::size_t slot = 0U; slot < 3U; ++slot) {
            const double vertexWeight = smoothWeights[slot];
            if (!(vertexWeight > 1.0e-4)) {
                continue;
            }
            const auto& descriptor = relief.columns[vertexCellIndices[slot]];
            const glm::dvec3 relativeMeters =
                (surfaceDirection - descriptor.columnDirectionUnit) * relief.planetRadiusMeters;
            const double crossStrikeWarpedMeters =
                glm::dot(relativeMeters, descriptor.dipDirectionUnit) + macroStrikeWarpMeters;
            const double alongStrikeMeters = glm::dot(relativeMeters, descriptor.strikeDirectionUnit);

            LandformEvaluation vertexLandform{};
            if (descriptor.thrustIntensity > 0.0) {
                const bool allowOverhang = relief.hasThrustOverhangs && slot == dominantIndex;
                vertexLandform =
                    evaluateThrustBeltLandform(descriptor, crossStrikeWarpedMeters, alongStrikeMeters, strikeEnvelope,
                                               regionalMassifRidge, alpineCragNoise, vertexWeight, allowOverhang);
                if (vertexLandform.hasOverhang) {
                    sample.hasOverhang = true;
                    overhangFloorDropFromTopMeters = vertexWeight * (vertexLandform.elevationOffsetMeters -
                                                                     vertexLandform.overhangFloorOffsetMeters);
                    overhangCeilingDropFromTopMeters = vertexWeight * (vertexLandform.elevationOffsetMeters -
                                                                       vertexLandform.overhangCeilingOffsetMeters);
                }
            } else if (descriptor.riftIntensity > 0.0) {
                vertexLandform = evaluateRiftValleyLandform(descriptor, crossStrikeWarpedMeters, strikeEnvelope,
                                                            regionalMassifRidge, alpineCragNoise);
            } else if (descriptor.strikeSlipIntensity > 0.0) {
                vertexLandform = evaluateStrikeSlipLandform(descriptor, crossStrikeWarpedMeters, strikeEnvelope,
                                                            regionalMassifRidge, alpineCragNoise);
            } else if (descriptor.relictReliefIntensity > 0.0) {
                TectonicColumnDescriptor relictThrust = descriptor;
                relictThrust.thrustIntensity =
                    descriptor.relictReliefIntensity *
                    (maximumRelictHighlandAmplitudeMeters / maximumThrustMacroAmplitudeMeters);
                vertexLandform =
                    evaluateThrustBeltLandform(relictThrust, crossStrikeWarpedMeters, alongStrikeMeters, strikeEnvelope,
                                               regionalMassifRidge, alpineCragNoise, vertexWeight, false);
            } else if (descriptor.relictReliefIntensity < 0.0) {
                TectonicColumnDescriptor relictRift = descriptor;
                relictRift.riftIntensity = (-descriptor.relictReliefIntensity) *
                                           (maximumRelictBasinAmplitudeMeters / maximumRiftMacroAmplitudeMeters);
                vertexLandform = evaluateRiftValleyLandform(relictRift, crossStrikeWarpedMeters, strikeEnvelope,
                                                            regionalMassifRidge, alpineCragNoise);
            }

            totalElevationOffsetMeters += vertexWeight * vertexLandform.elevationOffsetMeters;
            totalAlbedoContrast += vertexWeight * 0.65 * vertexLandform.albedoContrastFactor;
        }

        if (sample.hasOverhang) {
            sample.overhangFloorOffsetMeters = totalElevationOffsetMeters - overhangFloorDropFromTopMeters;
            sample.overhangCeilingOffsetMeters = totalElevationOffsetMeters - overhangCeilingDropFromTopMeters;
        }
    }

    // 3. Compactly supported zero-mean volcanic edifices, calderas, and active glowing summit vents.
    if (hasAnyVolcanoes) {
        for (std::size_t slot = 0U; slot < 3U; ++slot) {
            const auto& descriptor = relief.columns[vertexCellIndices[slot]];
            if (!(descriptor.volcanicEdificeHeightMeters > 1.0)) {
                continue;
            }
            const VolcanicEvaluation volcano = evaluateVolcanicEdifice(
                descriptor, surfaceDirection, worldPositionMeters, relief.planetRadiusMeters, baseSeedSalt);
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
            maximumCalderaTemperatureKelvin =
                std::max(maximumCalderaTemperatureKelvin, volcano.minimumCalderaTemperatureKelvin);
        }
    }

    sample.elevationOffsetMeters = totalElevationOffsetMeters;
    sample.minimumCalderaTemperatureKelvin = maximumCalderaTemperatureKelvin;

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
