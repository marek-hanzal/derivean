// Focused mathematical verification of planet-fixed 3D convective reanchor invariance across real alignTerrainChart
// transitions, strict T <= baseRiftPeakKelvin <= T_bulk physical bounds, and 555 nm Wien near/far linear-radiance
// conservation across sub-liquidus, full-superheat, partial-meltout, supercritical, and real 2D Voronoi rift profiles.
#pragma once

#include "planet-surface/fn/BuildMagmaCrustShaderUniforms.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-relief/constant/MagmaOceanCrustConstants.hpp"
#include "surface-relief/fn/EvaluateMagmaCrustVoronoi.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::application::test {
namespace magmaConvectionMirror {

[[nodiscard]] inline float smoothstepFloat(float edgeZero, float edgeOne, float value) noexcept {
    const float unit = std::clamp((value - edgeZero) / std::max(edgeOne - edgeZero, 1.0e-6f), 0.0f, 1.0f);
    return unit * unit * (3.0f - 2.0f * unit);
}

[[nodiscard]] inline glm::vec3 sampleUnitGradient(glm::uvec3 cell) noexcept {
    glm::uvec3 value = cell * 1664525U + 1013904223U;
    value.x += value.y * value.z;
    value.y += value.z * value.x;
    value.z += value.x * value.y;
    value ^= value >> 16U;
    value.x += value.y * value.z;
    value.y += value.z * value.x;
    value.z += value.x * value.y;
    static constexpr std::array<glm::vec3, 16U> gradientTable{{
        {0.7071068f, 0.7071068f, 0.0f},
        {-0.7071068f, 0.7071068f, 0.0f},
        {0.7071068f, -0.7071068f, 0.0f},
        {-0.7071068f, -0.7071068f, 0.0f},
        {0.7071068f, 0.0f, 0.7071068f},
        {-0.7071068f, 0.0f, 0.7071068f},
        {0.7071068f, 0.0f, -0.7071068f},
        {-0.7071068f, 0.0f, -0.7071068f},
        {0.0f, 0.7071068f, 0.7071068f},
        {0.0f, -0.7071068f, 0.7071068f},
        {0.0f, 0.7071068f, -0.7071068f},
        {0.0f, -0.7071068f, -0.7071068f},
        {0.5773503f, 0.5773503f, 0.5773503f},
        {-0.5773503f, 0.5773503f, -0.5773503f},
        {-0.5773503f, -0.5773503f, 0.5773503f},
        {0.5773503f, -0.5773503f, -0.5773503f},
    }};
    return gradientTable[value.z & 15U];
}

[[nodiscard]] inline glm::vec4 evaluateQuinticThreeDimensional(glm::ivec3 anchorCell, glm::vec3 anchorFraction,
                                                               glm::vec3 deltaWorldMeters, float inversePeriod,
                                                               glm::uvec3 salt) noexcept {
    const glm::vec3 shifted = anchorFraction + deltaWorldMeters * inversePeriod;
    const glm::vec3 deltaFloor = glm::floor(shifted);
    const glm::uvec3 origin = glm::uvec3(anchorCell + glm::ivec3(deltaFloor)) + salt;
    const glm::vec3 local = shifted - deltaFloor;
    std::array<glm::vec3, 8U> gradients{};
    std::array<float, 8U> dots{};
    for (std::uint32_t corner = 0U; corner < 8U; ++corner) {
        const glm::uvec3 bits{corner & 1U, (corner >> 1U) & 1U, (corner >> 2U) & 1U};
        gradients[corner] = sampleUnitGradient(origin + bits);
        dots[corner] = glm::dot(gradients[corner], local - glm::vec3(bits));
    }
    const glm::vec3 fade = local * local * local * (local * (6.0f * local - 15.0f) + 10.0f);
    const glm::vec3 fadeDerivative = 30.0f * local * local * (local - 1.0f) * (local - 1.0f);
    const float termX = dots[1] - dots[0], termY = dots[2] - dots[0], termZ = dots[4] - dots[0];
    const float termXY = dots[0] - dots[1] - dots[2] + dots[3];
    const float termYZ = dots[0] - dots[2] - dots[4] + dots[6];
    const float termZX = dots[0] - dots[1] - dots[4] + dots[5];
    const float termXYZ = -dots[0] + dots[1] + dots[2] - dots[3] + dots[4] - dots[5] - dots[6] + dots[7];
    const float value = dots[0] + termX * fade.x + termY * fade.y + termZ * fade.z + termXY * fade.x * fade.y +
                        termYZ * fade.y * fade.z + termZX * fade.z * fade.x + termXYZ * fade.x * fade.y * fade.z;
    const glm::vec3 gradient =
        glm::mix(glm::mix(glm::mix(gradients[0], gradients[1], fade.x), glm::mix(gradients[2], gradients[3], fade.x),
                          fade.y),
                 glm::mix(glm::mix(gradients[4], gradients[5], fade.x), glm::mix(gradients[6], gradients[7], fade.x),
                          fade.y),
                 fade.z) +
        fadeDerivative * glm::vec3{termX + termXY * fade.y + termZX * fade.z + termXYZ * fade.y * fade.z,
                                   termY + termYZ * fade.z + termXY * fade.x + termXYZ * fade.z * fade.x,
                                   termZ + termZX * fade.x + termYZ * fade.y + termXYZ * fade.x * fade.y};
    return {value, gradient.x, gradient.y, gradient.z};
}

[[nodiscard]] inline float blendTemperatureWien(float baseKelvin, float targetKelvin, float weight, float minimumKelvin,
                                                float maximumKelvin) noexcept {
    constexpr float wienConstant = 26'000.0f;
    const float reference = std::max(std::max(baseKelvin, targetKelvin), 1.0f);
    const float relativeBase =
        std::exp(std::max(wienConstant * (1.0f / reference - 1.0f / std::max(baseKelvin, 1.0f)), -60.0f));
    const float relativeTarget =
        std::exp(std::max(wienConstant * (1.0f / reference - 1.0f / std::max(targetKelvin, 1.0f)), -60.0f));
    const float blended =
        std::clamp(relativeBase + std::clamp(weight, 0.0f, 1.0f) * (relativeTarget - relativeBase), 1.0e-12f, 1.0f);
    const float denominator = 1.0f - (reference * std::log(blended)) / wienConstant;
    return denominator > 1.0e-5f ? std::clamp(reference / denominator, minimumKelvin, maximumKelvin) : minimumKelvin;
}

[[nodiscard]] inline float evaluateConvectivePixelKelvin(const render::world::MagmaCrustScaleOriginUniforms& scaleZero,
                                                         glm::vec3 deltaWorldMeters, glm::vec3 worldUpUnit,
                                                         float basePixelKelvin, float baseRiftPeakKelvin,
                                                         float crustFloorKelvin, float meltoutFraction,
                                                         float liquidExposure, float elapsedSeconds,
                                                         float fineStochasticFade) noexcept {
    const float activeSkinFactor = 1.0f - meltoutFraction;
    const float moltenWeight = smoothstepFloat(0.05f, 0.50f, liquidExposure);
    const float upperBoundKelvin = std::max(baseRiftPeakKelvin, crustFloorKelvin);
    const float safeBase = std::min(basePixelKelvin, upperBoundKelvin);
    if (activeSkinFactor <= 1.0e-3f || moltenWeight <= 1.0e-3f) {
        return safeBase;
    }
    const glm::vec3 advected = deltaWorldMeters + glm::vec3{0.085f, 0.032f, -0.064f} * elapsedSeconds;
    const glm::vec4 broad = evaluateQuinticThreeDimensional(
        glm::ivec3(scaleZero.fineNoiseCellAndReserved), glm::vec3(scaleZero.fineNoiseFractionAndInversePeriod),
        advected, scaleZero.fineNoiseFractionAndInversePeriod.w, {419U, 733U, 157U});
    const glm::vec3 warped = advected + glm::cross(worldUpUnit, glm::vec3{broad.y, broad.z, broad.w}) * 0.58f;
    const glm::ivec3 microCell(scaleZero.microNoiseCellAndReserved);
    const glm::vec3 microFraction(scaleZero.microNoiseFractionAndInversePeriod);
    const float microInversePeriod = scaleZero.microNoiseFractionAndInversePeriod.w;
    const glm::vec4 filament = evaluateQuinticThreeDimensional(microCell * 2, microFraction * 2.0f, warped,
                                                               microInversePeriod * 2.0f, {881U, 271U, 607U});
    const float fineWeight = smoothstepFloat(0.04f, 0.26f, fineStochasticFade);
    const glm::vec4 fine = fineWeight > 1.0e-3f
                               ? evaluateQuinticThreeDimensional(microCell * 4, microFraction * 4.0f, warped,
                                                                 microInversePeriod * 4.0f, {313U, 541U, 977U}) *
                                     fineWeight
                               : glm::vec4{0.0f};
    const float primaryVein =
        std::pow(std::clamp(1.0f - std::abs(filament.x * 1.45f + 0.22f * fine.x), 0.0f, 1.0f), 3.6f);
    const float secondaryVein =
        std::pow(std::clamp(1.0f - std::abs(broad.x * 1.45f - 0.28f * filament.x), 0.0f, 1.0f), 4.2f);
    const float vein = std::clamp(std::max(primaryVein, 0.78f * secondaryVein), 0.0f, 1.0f);
    const float rawClot = 0.56f * broad.x + 0.44f * filament.x + 0.14f * fine.x;
    const float skinClot = smoothstepFloat(-0.02f, 0.46f, rawClot) * (1.0f - 0.94f * vein);
    const float charredClot = smoothstepFloat(0.24f, 0.58f, rawClot) * (1.0f - 0.97f * vein);
    const float effectiveMeanShift =
        static_cast<float>(engine::surfaceExplorer::magmaCrustRiftMeanCoolingInverseKelvin) * activeSkinFactor;
    const float totalShift =
        std::max(3.6e-5f * (1.0f - vein) + 1.05e-4f * skinClot + 1.30e-4f * charredClot, 0.0f) * activeSkinFactor;
    const float localPeakInverse = (1.0f / std::max(safeBase, 300.0f)) - effectiveMeanShift;
    const float localPeakKelvin = localPeakInverse > 1.0e-5f
                                      ? std::clamp(1.0f / localPeakInverse, crustFloorKelvin, upperBoundKelvin)
                                      : upperBoundKelvin;
    const float convectiveKelvin =
        std::clamp(1.0f / ((1.0f / localPeakKelvin) + totalShift), crustFloorKelvin, upperBoundKelvin);
    return blendTemperatureWien(safeBase, convectiveKelvin, moltenWeight * activeSkinFactor, crustFloorKelvin,
                                upperBoundKelvin);
}

[[nodiscard]] inline glm::dvec3 anchorWorldMetersOf(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                    double radiusMeters) noexcept {
    const glm::dvec3 surfaceChart = engine::surfaceExplorer::projectSurfaceChart(explorer.chartMeters, radiusMeters);
    return explorer.east * surfaceChart.x + explorer.up * (radiusMeters + surfaceChart.y) +
           explorer.south * surfaceChart.z;
}

} // namespace magmaConvectionMirror

[[nodiscard]] inline bool verifyMagmaConvectionReanchorAndRadianceParity(
    const engine::surfaceExplorer::SurfaceRelief& activeRelief, double inflatedRadiusMeters) noexcept {
    using namespace engine::surfaceExplorer;
    using namespace render::world;
    const SurfaceExplorer firstExplorer =
        relocateOnTerrainChart(SurfaceExplorer{}, glm::normalize(glm::dvec3{0.0, 1.0, 0.0}), inflatedRadiusMeters);
    SurfaceExplorer secondExplorer = firstExplorer;
    secondExplorer.chartMeters = {50'000.0, 12'000.0};
    if (!alignTerrainChart(secondExplorer, inflatedRadiusMeters)) {
        return false;
    }

    const auto firstUniforms = buildMagmaCrustShaderUniforms(firstExplorer, inflatedRadiusMeters, &activeRelief);
    const auto secondUniforms = buildMagmaCrustShaderUniforms(secondExplorer, inflatedRadiusMeters, &activeRelief);
    const double resolvedRadius = static_cast<double>(firstUniforms.anchorSurfaceChartAndRadius.w);
    const glm::dvec3 firstAnchorWorld = magmaConvectionMirror::anchorWorldMetersOf(firstExplorer, resolvedRadius);
    const glm::dvec3 secondAnchorWorld = magmaConvectionMirror::anchorWorldMetersOf(secondExplorer, resolvedRadius);
    const glm::dvec3 testWorldMeters =
        glm::normalize(secondAnchorWorld + secondExplorer.east * 12.3 - secondExplorer.south * 7.8) * resolvedRadius;
    const glm::vec3 worldUpUnit = glm::vec3(glm::normalize(testWorldMeters));
    const float testFarRiftKelvin =
        1.0f / (1.0f / 1800.0f + static_cast<float>(magmaCrustRiftMeanCoolingInverseKelvin));
    const float firstKelvin = magmaConvectionMirror::evaluateConvectivePixelKelvin(
        firstUniforms.scales[0], glm::vec3(testWorldMeters - firstAnchorWorld), worldUpUnit, testFarRiftKelvin, 1800.0f,
        700.0f, 0.0f, 1.0f, 14.5f, 1.0f);
    const float secondKelvin = magmaConvectionMirror::evaluateConvectivePixelKelvin(
        secondUniforms.scales[0], glm::vec3(testWorldMeters - secondAnchorWorld), worldUpUnit, testFarRiftKelvin,
        1800.0f, 700.0f, 0.0f, 1.0f, 14.5f, 1.0f);
    if (std::abs(firstKelvin - secondKelvin) > 0.25f) {
        return false;
    }

    constexpr glm::vec3 basaltAlbedo{0.048f, 0.045f, 0.043f};
    for (const double bulkKelvin : {1400.0, 1460.0, 1521.0, 1982.0, 2600.0, 2900.0, 3200.0}) {
        const double superheat =
            std::clamp((bulkKelvin - defaultMagmaCrustSolidusKelvin) /
                           std::max(1.0, defaultMagmaCrustLiquidusKelvin - defaultMagmaCrustSolidusKelvin),
                       0.0, 1.0);
        const float meltout = static_cast<float>(magmaCrustSmoothRamp(
            bulkKelvin, magmaCrustSuperheatedMeltoutStartKelvin, magmaCrustSuperheatedMeltoutCompleteKelvin));
        const float baseRiftPeak = static_cast<float>(bulkKelvin * (0.95 + 0.05 * superheat));
        const float crustFloor = static_cast<float>(
            std::min(defaultMagmaCrustSolidusKelvin * (0.436 + 0.100 * superheat), static_cast<double>(baseRiftPeak)));
        double nearRadianceSum = 0.0;
        double farRadianceSum = 0.0;
        for (int row = 0; row < 40; ++row) {
            for (int column = 0; column < 40; ++column) {
                const glm::dvec3 offsetWorld{static_cast<double>(column - 20) * 0.55, 0.0,
                                             static_cast<double>(row - 20) * 0.55};
                const glm::dvec3 directionUnit = glm::normalize(firstAnchorWorld + offsetWorld);
                const MagmaOceanCrustSample fieldSample = evaluateMagmaOceanCrust(
                    {directionUnit, resolvedRadius, bulkKelvin, defaultMagmaCrustSolidusKelvin,
                     defaultMagmaCrustLiquidusKelvin, 2.0, 1.0, 0.40, 12.0, 0.25, 0x4D41474D413031ULL, false, false},
                    basaltAlbedo);
                const float pixelKelvin = magmaConvectionMirror::evaluateConvectivePixelKelvin(
                    firstUniforms.scales[0], glm::vec3(offsetWorld), glm::vec3(directionUnit),
                    fieldSample.surfaceTemperatureKelvin, baseRiftPeak, crustFloor, meltout,
                    fieldSample.exposedMagmaFraction, 12.0f, 1.0f);
                if (pixelKelvin > baseRiftPeak + 1.0e-3f || pixelKelvin > static_cast<float>(bulkKelvin) + 1.0e-3f) {
                    return false;
                }
                const double referenceKelvin = static_cast<double>(baseRiftPeak);
                nearRadianceSum +=
                    std::exp(26'000.0 * (1.0 / referenceKelvin - 1.0 / std::max<double>(pixelKelvin, 1.0)));
                farRadianceSum +=
                    std::exp(26'000.0 * (1.0 / referenceKelvin -
                                         1.0 / std::max<double>(fieldSample.surfaceTemperatureKelvin, 1.0)));
            }
        }
        const double nearOverFarRatio = nearRadianceSum / std::max(farRadianceSum, 1.0e-12);
        std::printf(
            "[magma-ocean-crust] 2d-rift-parity T=%.0fK s=%.2f meltout=%.2f nearOverFarWien=%.4f reanchor=%.4fK\n",
            bulkKelvin, superheat, meltout, nearOverFarRatio, std::abs(firstKelvin - secondKelvin));
        if (nearOverFarRatio < 0.92 || nearOverFarRatio > 1.08) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test
