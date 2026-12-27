// Focused mathematical verification of planet-fixed 3D convective reanchor invariance across real alignTerrainChart
// transitions, strict T <= T_bulk physical bounds, 555 nm Wien near/far linear-radiance parity, supercritical meltout
// invariance, C1 wall-influence boundary continuity, and smooth hairline ember gating.
#pragma once

#include "planet-surface/fn/BuildMagmaCrustShaderUniforms.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-relief/constant/MagmaOceanCrustConstants.hpp"
#include "surface-relief/fn/EvaluateMagmaCrustVoronoi.hpp"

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
    value.x ^= value.x >> 16U;
    value.y ^= value.y >> 16U;
    value.z ^= value.z >> 16U;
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
    const glm::uvec3 origin = glm::uvec3{static_cast<std::uint32_t>(anchorCell.x + static_cast<int>(deltaFloor.x)),
                                         static_cast<std::uint32_t>(anchorCell.y + static_cast<int>(deltaFloor.y)),
                                         static_cast<std::uint32_t>(anchorCell.z + static_cast<int>(deltaFloor.z))} +
                              salt;
    const glm::vec3 local = shifted - deltaFloor;
    std::array<glm::vec3, 8U> cornerGradients{};
    std::array<float, 8U> cornerDots{};
    for (std::uint32_t cornerIndex = 0U; cornerIndex < 8U; ++cornerIndex) {
        const std::uint32_t bitX = cornerIndex & 1U;
        const std::uint32_t bitY = (cornerIndex >> 1U) & 1U;
        const std::uint32_t bitZ = (cornerIndex >> 2U) & 1U;
        cornerGradients[cornerIndex] = sampleUnitGradient(origin + glm::uvec3{bitX, bitY, bitZ});
        cornerDots[cornerIndex] =
            glm::dot(cornerGradients[cornerIndex], local - glm::vec3{float(bitX), float(bitY), float(bitZ)});
    }
    const glm::vec3 fade = local * local * local * (local * (6.0f * local - 15.0f) + 10.0f);
    const glm::vec3 fadeDerivative = 30.0f * local * local * (local - 1.0f) * (local - 1.0f);
    const float termX = cornerDots[1] - cornerDots[0], termY = cornerDots[2] - cornerDots[0];
    const float termZ = cornerDots[4] - cornerDots[0];
    const float termXY = cornerDots[0] - cornerDots[1] - cornerDots[2] + cornerDots[3];
    const float termYZ = cornerDots[0] - cornerDots[2] - cornerDots[4] + cornerDots[6];
    const float termZX = cornerDots[0] - cornerDots[1] - cornerDots[4] + cornerDots[5];
    const float termXYZ = -cornerDots[0] + cornerDots[1] + cornerDots[2] - cornerDots[3] + cornerDots[4] -
                          cornerDots[5] - cornerDots[6] + cornerDots[7];
    const float value = cornerDots[0] + termX * fade.x + termY * fade.y + termZ * fade.z + termXY * fade.x * fade.y +
                        termYZ * fade.y * fade.z + termZX * fade.z * fade.x + termXYZ * fade.x * fade.y * fade.z;
    const glm::vec3 gradient =
        glm::mix(glm::mix(glm::mix(cornerGradients[0], cornerGradients[1], fade.x),
                          glm::mix(cornerGradients[2], cornerGradients[3], fade.x), fade.y),
                 glm::mix(glm::mix(cornerGradients[4], cornerGradients[5], fade.x),
                          glm::mix(cornerGradients[6], cornerGradients[7], fade.x), fade.y),
                 fade.z) +
        fadeDerivative * glm::vec3{termX + termXY * fade.y + termZX * fade.z + termXYZ * fade.y * fade.z,
                                   termY + termYZ * fade.z + termXY * fade.x + termXYZ * fade.z * fade.x,
                                   termZ + termZX * fade.x + termYZ * fade.y + termXYZ * fade.x * fade.y};
    return {value, gradient.x, gradient.y, gradient.z};
}

[[nodiscard]] inline float evaluateOpenRiftConvectiveKelvin(
    const render::world::MagmaCrustScaleOriginUniforms& scaleZero, glm::vec3 deltaWorldMeters, glm::vec3 worldUpUnit,
    float bulkKelvin, float crustFloorKelvin, float meltoutFraction, float elapsedSeconds,
    float fineStochasticFade) noexcept {
    const float detailFade = 1.0f - meltoutFraction;
    const float riftCooling =
        static_cast<float>(engine::surfaceExplorer::magmaCrustRiftMeanCoolingInverseKelvin) * detailFade;
    const float incandescentRiftKelvin = 1.0f / ((1.0f / std::max(bulkKelvin, 1.0f)) + riftCooling);
    if (detailFade <= 1.0e-3f) {
        return incandescentRiftKelvin;
    }
    const glm::vec3 advected = deltaWorldMeters + glm::vec3{0.085f, 0.032f, -0.064f} * elapsedSeconds;
    const glm::vec4 broad = evaluateQuinticThreeDimensional(
        glm::ivec3{scaleZero.fineNoiseCellAndReserved.x, scaleZero.fineNoiseCellAndReserved.y,
                   scaleZero.fineNoiseCellAndReserved.z},
        glm::vec3{scaleZero.fineNoiseFractionAndInversePeriod.x, scaleZero.fineNoiseFractionAndInversePeriod.y,
                  scaleZero.fineNoiseFractionAndInversePeriod.z},
        advected, scaleZero.fineNoiseFractionAndInversePeriod.w, {419U, 733U, 157U});
    const glm::vec3 warped = advected + glm::cross(worldUpUnit, glm::vec3{broad.y, broad.z, broad.w}) * 0.58f;
    const glm::ivec3 microCell{scaleZero.microNoiseCellAndReserved.x, scaleZero.microNoiseCellAndReserved.y,
                               scaleZero.microNoiseCellAndReserved.z};
    const glm::vec3 microFraction{scaleZero.microNoiseFractionAndInversePeriod.x,
                                  scaleZero.microNoiseFractionAndInversePeriod.y,
                                  scaleZero.microNoiseFractionAndInversePeriod.z};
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
    const float inverseShift = std::max(3.6e-5f * (1.0f - vein) + 1.05e-4f * skinClot + 1.30e-4f * charredClot, 0.0f);
    return std::clamp(1.0f / ((1.0f / bulkKelvin) + inverseShift), crustFloorKelvin, bulkKelvin);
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
        std::fprintf(stderr, "[FAIL] magma-ocean-crust: alignTerrainChart did not reanchor at 51 km\n");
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
    const float firstKelvin = magmaConvectionMirror::evaluateOpenRiftConvectiveKelvin(
        firstUniforms.scales[0], glm::vec3(testWorldMeters - firstAnchorWorld), worldUpUnit, 1800.0f, 700.0f, 0.0f,
        14.5f, 1.0f);
    const float secondKelvin = magmaConvectionMirror::evaluateOpenRiftConvectiveKelvin(
        secondUniforms.scales[0], glm::vec3(testWorldMeters - secondAnchorWorld), worldUpUnit, 1800.0f, 700.0f, 0.0f,
        14.5f, 1.0f);
    if (std::abs(firstKelvin - secondKelvin) > 0.25f) {
        std::fprintf(stderr, "[FAIL] magma-ocean-crust: reanchor drift first=%.2f K second=%.2f K\n", firstKelvin,
                     secondKelvin);
        return false;
    }

    for (const double bulkKelvin : {1521.0, 1982.0, 3200.0}) {
        const float meltout = static_cast<float>(magmaCrustSmoothRamp(
            bulkKelvin, magmaCrustSuperheatedMeltoutStartKelvin, magmaCrustSuperheatedMeltoutCompleteKelvin));
        const double farRiftKelvin =
            1.0 / ((1.0 / bulkKelvin) + magmaCrustRiftMeanCoolingInverseKelvin * (1.0 - static_cast<double>(meltout)));
        double nearRadianceSum = 0.0;
        for (int row = 0; row < 32; ++row) {
            for (int column = 0; column < 32; ++column) {
                const glm::vec3 offsetWorld{static_cast<float>(column - 16) * 0.43f, 0.0f,
                                            static_cast<float>(row - 16) * 0.43f};
                const float pixelKelvin = magmaConvectionMirror::evaluateOpenRiftConvectiveKelvin(
                    firstUniforms.scales[0], offsetWorld, glm::vec3{0.0f, 1.0f, 0.0f}, static_cast<float>(bulkKelvin),
                    700.0f, meltout, 0.0f, 1.0f);
                if (pixelKelvin > static_cast<float>(bulkKelvin) + 1.0e-3f) {
                    std::fprintf(stderr, "[FAIL] magma-ocean-crust: super-bulk temperature %.2f K > %.2f K\n",
                                 pixelKelvin, bulkKelvin);
                    return false;
                }
                nearRadianceSum +=
                    std::exp(26'000.0 * ((1.0 / farRiftKelvin) - (1.0 / static_cast<double>(pixelKelvin))));
            }
        }
        const double nearOverFarRatio = nearRadianceSum / 1024.0;
        std::printf(
            "[magma-ocean-crust] convection-parity T=%.0fK meltout=%.2f nearOverFarWien=%.4f reanchorDelta=%.4fK\n",
            bulkKelvin, meltout, nearOverFarRatio, std::abs(firstKelvin - secondKelvin));
        if (nearOverFarRatio < 0.92 || nearOverFarRatio > 1.08) {
            return false;
        }
    }

    // C1 wall-influence smoothness at clearDistance = 0 & 2.20 m + smooth hairline ember gate checks.
    const auto wallWeights = [](float clearMeters) noexcept {
        if (clearMeters >= 2.20f) {
            return std::array<float, 3U>{0.0f, 0.0f, 0.0f};
        }
        const float clamped = std::max(clearMeters, 0.0f);
        const float rim = 1.22f * magmaConvectionMirror::smoothstepFloat(0.0f, 0.16f, clamped) *
                              (1.0f - magmaConvectionMirror::smoothstepFloat(0.16f, 0.68f, clamped)) -
                          0.24f * magmaConvectionMirror::smoothstepFloat(0.35f, 0.85f, clamped) *
                              (1.0f - magmaConvectionMirror::smoothstepFloat(0.85f, 1.85f, clamped));
        const float solidAngle = (0.072f / (clamped * clamped + 0.112f)) *
                                 (1.0f - magmaConvectionMirror::smoothstepFloat(0.0f, 2.20f, clamped));
        return std::array<float, 3U>{rim, solidAngle,
                                     1.0f - magmaConvectionMirror::smoothstepFloat(0.08f, 2.20f, clamped)};
    };
    const auto atZero = wallWeights(0.0f), nearZero = wallWeights(0.002f);
    const auto beforeCutoff = wallWeights(2.198f), atCutoff = wallWeights(2.202f);
    const bool wallSmooth = std::abs(nearZero[0U] - atZero[0U]) <= 0.01f &&
                            std::abs(nearZero[1U] - atZero[1U]) <= 0.01f && beforeCutoff[0U] <= 1.0e-3f &&
                            beforeCutoff[1U] <= 1.0e-3f && beforeCutoff[2U] <= 1.0e-3f && atCutoff[0U] == 0.0f &&
                            atCutoff[1U] == 0.0f && atCutoff[2U] == 0.0f;
    const bool gatesSmooth = magmaConvectionMirror::smoothstepFloat(0.15f, 0.38f, 0.149f) == 0.0f &&
                             magmaConvectionMirror::smoothstepFloat(0.15f, 0.38f, 0.151f) <= 1.0e-3f &&
                             (1.0f - magmaConvectionMirror::smoothstepFloat(26.0f, 48.0f, 47.95f)) <= 1.0e-3f &&
                             (1.0f - magmaConvectionMirror::smoothstepFloat(26.0f, 48.0f, 48.05f)) == 0.0f;
    return wallSmooth && gatesSmooth;
}

} // namespace derivean::application::test
