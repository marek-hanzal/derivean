#include "GpuContractTests.hpp"
#include "StratigraphicShellGpuDispatchHelper.hpp"

#include "analytical-contouring/fn/BuildAnalyticalHermiteGrid.hpp"
#include "analytical-contouring/fn/EvaluateAnalyticalStratifiedField.hpp"
#include "analytical-contouring/fn/SolveAnalyticalPlaneQuadric.hpp"
#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"
#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "stratigraphic-shell/fn/EvaluateStratigraphicShellRaymarch.hpp"
#include "stratigraphic-shell/schema/StratigraphicShellRaymarchGpuQuery.hpp"
#include "stratigraphic-shell/schema/StratigraphicShellRaymarchResult.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace derivean::engine::analyticalContouring;
using namespace derivean::engine::breaklineMeshlets;
using namespace derivean::render::stratigraphicShell;

static_assert(sizeof(StratigraphicHorizonRecord) == 48U);
static_assert(sizeof(JointCleavageFrame) == 64U);
static_assert(sizeof(CompiledStratigraphicShellBlock) == 896U);
static_assert(offsetof(CompiledStratigraphicShellBlock, primaryJointAnchorPhaseOffset) == 56U);
static_assert(offsetof(CompiledStratigraphicShellBlock, secondaryJointAnchorPhaseOffset) == 60U);
static_assert(offsetof(CompiledStratigraphicShellBlock, cleavageFrame) == 64U);
static_assert(offsetof(CompiledStratigraphicShellBlock, horizons) == 128U);
static_assert(sizeof(StratigraphicShellRaymarchGpuQuery) == 80U);
static_assert(sizeof(StratigraphicShellRaymarchResult) == 64U);

[[nodiscard]] CompiledStratigraphicShellBlock buildParityStratigraphicShellBlock() noexcept {
    CompiledStratigraphicShellBlock rawBlock{};
    rawBlock.shellDepthAndTransitionMeters.x = 6.0f;
    rawBlock.farTransitionAndElevationBoundsMeters.y = 0.0f;
    rawBlock.farTransitionAndElevationBoundsMeters.z = 40.0f;
    rawBlock.horizonCount = 4U;
    rawBlock.horizons[0] = {{0.0f, 10.0f, 0.0f, 0.88f}, {0.50f, 0.44f, 0.36f, 0.78f}, {0.55f, 0.05f, 0.08f, 0.60f}};
    rawBlock.horizons[1] = {{10.0f, 18.0f, 2.0f, 0.72f}, {0.46f, 0.38f, 0.30f, 0.82f}, {0.55f, 0.10f, 0.15f, 0.65f}};
    rawBlock.horizons[2] = {{18.0f, 28.0f, 6.0f, 0.28f}, {0.34f, 0.31f, 0.28f, 0.90f}, {0.60f, 0.85f, 0.45f, 0.80f}};
    rawBlock.horizons[3] = {{28.0f, 40.0f, 0.0f, 0.94f}, {0.58f, 0.48f, 0.36f, 0.72f}, {0.50f, 0.02f, 0.05f, 0.75f}};
    return sanitizeCompiledStratigraphicShellBlock(rawBlock);
}

[[nodiscard]] StratigraphicShellRaymarchGpuQuery makeGpuQuery(std::uint32_t blockIndex, glm::vec3 entryMeters,
                                                              glm::vec3 viewDirection, float distanceMeters,
                                                              glm::vec3 lightDirection = {1.0f, 1.0f, 0.0f}) noexcept {
    return StratigraphicShellRaymarchGpuQuery{
        .entryPositionAndDistanceMeters = glm::vec4{entryMeters, distanceMeters},
        .macroWallUnitNormalAndReserved = glm::vec4{1.0f, 0.0f, 0.0f, 0.0f},
        .viewRayDirectionUnitAndReserved = glm::vec4{glm::normalize(viewDirection), 0.0f},
        .lightDirectionUnitAndReserved = glm::vec4{glm::normalize(lightDirection), 0.0f},
        .shellBlockIndex = blockIndex,
        .linearStepCount = 8U,
        .binaryRefinementStepCount = 6U,
        .shadowStepCount = 6U,
    };
}

[[nodiscard]] StratigraphicShellRaymarchInput toReferenceInput(
    const StratigraphicShellRaymarchGpuQuery& query) noexcept {
    return StratigraphicShellRaymarchInput{
        .entryPositionMeters = glm::vec3{query.entryPositionAndDistanceMeters},
        .macroWallUnitNormal = glm::vec3{query.macroWallUnitNormalAndReserved},
        .viewRayDirectionUnit = glm::vec3{query.viewRayDirectionUnitAndReserved},
        .lightDirectionUnit = glm::vec3{query.lightDirectionUnitAndReserved},
        .distanceFromObserverMeters = query.entryPositionAndDistanceMeters.w,
        .linearStepCount = query.linearStepCount,
        .binaryRefinementStepCount = query.binaryRefinementStepCount,
        .shadowStepCount = query.shadowStepCount,
    };
}

[[nodiscard]] float computeMaximumResultDifference(const StratigraphicShellRaymarchResult& gpuResult,
                                                   const StratigraphicShellRaymarchResult& cpuResult) noexcept {
    const auto componentDelta = [](glm::vec4 first, glm::vec4 second) noexcept {
        const glm::vec4 delta = glm::abs(first - second);
        return std::max({delta.x, delta.y, delta.z, delta.w});
    };
    return std::max(
        {componentDelta(gpuResult.hitPositionAndDisplacedDepthMeters, cpuResult.hitPositionAndDisplacedDepthMeters),
         componentDelta(gpuResult.surfaceNormalAndShadowVisibility, cpuResult.surfaceNormalAndShadowVisibility),
         componentDelta(gpuResult.effectiveAlbedoAndRoughness, cpuResult.effectiveAlbedoAndRoughness),
         std::abs(gpuResult.cementationFraction - cpuResult.cementationFraction),
         std::abs(gpuResult.shellFadeWeight - cpuResult.shellFadeWeight)});
}

} // namespace

bool verifyStratigraphicShellParityGpu(const render::device::GraphicsDevice& graphicsDevice) {
    const CompiledStratigraphicShellBlock baseBlock = buildParityStratigraphicShellBlock();

    CompiledStratigraphicShellBlock dualCleavageBlock = baseBlock;
    dualCleavageBlock.cleavageFrame.primaryJointNormalAndSpacingMeters = glm::vec4{0.0f, 0.0f, 1.0f, 4.0f};
    dualCleavageBlock.cleavageFrame.secondaryJointNormalAndSpacingMeters = glm::vec4{0.0f, 1.0f, 0.0f, 6.0f};
    dualCleavageBlock.cleavageFrame.cleavageModulationParameters = glm::vec4{0.40f, 0.0f, 0.90f, 0.60f};
    dualCleavageBlock = sanitizeCompiledStratigraphicShellBlock(dualCleavageBlock);

    CompiledStratigraphicShellBlock partingNotchOnlyBlock = baseBlock;
    for (StratigraphicHorizonRecord& horizon : partingNotchOnlyBlock.horizons) {
        horizon.elevationRecessionAndCementation.z = 0.0f;
    }
    partingNotchOnlyBlock.shellDepthAndTransitionMeters.x = 0.0f;
    partingNotchOnlyBlock.cleavageFrame.beddingPlaneNormalAndSpacingMeters = glm::vec4{0.0f, 1.0f, 0.0f, 2.0f};
    partingNotchOnlyBlock.cleavageFrame.cleavageModulationParameters = glm::vec4{0.0f, 0.65f, 0.0f, 0.0f};
    partingNotchOnlyBlock = sanitizeCompiledStratigraphicShellBlock(partingNotchOnlyBlock);

    CompiledStratigraphicShellBlock vanishingCleavageBlock = baseBlock;
    vanishingCleavageBlock.cleavageFrame.primaryJointNormalAndSpacingMeters = glm::vec4{0.0f, 0.0f, 1.0f, 4.0f};
    vanishingCleavageBlock.cleavageFrame.cleavageModulationParameters = glm::vec4{1.0e-3f, 0.0f, 0.90f, 0.0f};
    vanishingCleavageBlock = sanitizeCompiledStratigraphicShellBlock(vanishingCleavageBlock);

    CompiledStratigraphicShellBlock phaseAnchoredBlock = dualCleavageBlock;
    phaseAnchoredBlock.referenceOriginAndDipGradients = glm::vec4{10'240.0f, -2'048.0f, -0.04f, 0.02f};
    phaseAnchoredBlock.primaryJointAnchorPhaseOffset = 0.37f;
    phaseAnchoredBlock.secondaryJointAnchorPhaseOffset = 0.71f;
    phaseAnchoredBlock = sanitizeCompiledStratigraphicShellBlock(phaseAnchoredBlock);

    CompiledStratigraphicShellBlock shadingOnlyZeroDepthBlock = dualCleavageBlock;
    for (StratigraphicHorizonRecord& horizon : shadingOnlyZeroDepthBlock.horizons) {
        horizon.elevationRecessionAndCementation.z = 0.0f;
    }
    shadingOnlyZeroDepthBlock.shellDepthAndTransitionMeters.x = 0.0f;
    shadingOnlyZeroDepthBlock.blockFlags = stratigraphicShellBlockFlagShadingOnlyCleavageNormals;
    shadingOnlyZeroDepthBlock.cleavageFrame.beddingPlaneNormalAndSpacingMeters = glm::vec4{0.0f, 1.0f, 0.0f, 2.0f};
    shadingOnlyZeroDepthBlock.cleavageFrame.cleavageModulationParameters = glm::vec4{0.35f, 0.0f, 0.85f, 0.50f};
    shadingOnlyZeroDepthBlock = sanitizeCompiledStratigraphicShellBlock(shadingOnlyZeroDepthBlock);

    const std::array<CompiledStratigraphicShellBlock, 6U> shellBlocks{
        baseBlock,          dualCleavageBlock,         partingNotchOnlyBlock, vanishingCleavageBlock,
        phaseAnchoredBlock, shadingOnlyZeroDepthBlock,
    };

    const std::array<StratigraphicShellRaymarchGpuQuery, 19U> queries{
        makeGpuQuery(0U, {0.0f, 5.0f, 0.0f}, {-1.0f, 0.0f, 0.0f}, 4500.0f),
        makeGpuQuery(0U, {0.0f, 14.0f, 0.0f}, {-1.0f, 0.0f, 0.0f}, 4500.0f),
        makeGpuQuery(0U, {0.0f, 23.0f, 0.0f}, {-1.0f, 0.0f, 0.0f}, 4500.0f),
        makeGpuQuery(0U, {0.0f, 34.0f, 0.0f}, {-1.0f, 0.0f, 0.0f}, 4500.0f),
        makeGpuQuery(0U, {0.0f, 25.0f, 0.0f}, {-1.0f, 1.0f, 0.0f}, 4500.0f),
        makeGpuQuery(0U, {0.0f, 21.0f, 0.0f}, {-1.0f, -1.0f, 0.0f}, 4500.0f),
        makeGpuQuery(0U, {0.0f, 26.5f, 0.0f}, {-1.0f, 0.0f, 0.0f}, 4500.0f),
        makeGpuQuery(0U, {0.0f, 5.0f, 0.0f}, {-1.0f, 0.0f, 0.0f}, 4500.0f),
        makeGpuQuery(0U, {0.0f, 23.0f, 0.0f}, {-0.05f, 0.0f, 0.998749f}, 4500.0f),
        makeGpuQuery(0U, {0.0f, 23.0f, 0.0f}, {0.05f, 0.0f, 0.998749f}, 4500.0f),
        makeGpuQuery(1U, {0.0f, 22.5f, 1.0f}, {-1.0f, 0.0f, 0.0f}, 4500.0f),
        makeGpuQuery(1U, {0.0f, 22.5f, 3.0f}, {-1.0f, 0.0f, 0.0f}, 4500.0f),
        makeGpuQuery(3U, {0.0f, 23.0f, 1.0f}, {-1.0f, 0.0f, 0.0f}, 4500.0f),
        makeGpuQuery(2U, {0.0f, 10.0f, 0.0f}, {-1.0f, 0.0f, 0.0f}, 4500.0f),
        makeGpuQuery(0U, {0.0f, 23.0f, 0.0f}, {-1.0f, 0.0f, 0.0f}, defaultBandAMaximumDistanceMeters),
        makeGpuQuery(0U, {0.0f, 23.0f, 0.0f}, {-1.0f, 0.0f, 0.0f}, defaultBandBMaximumDistanceMeters),
        makeGpuQuery(4U, {10'240.0f, 22.5f, -2'047.0f}, {-1.0f, 0.0f, 0.0f}, 4500.0f),
        makeGpuQuery(5U, {0.0f, 22.5f, 1.0f}, {-1.0f, 0.0f, 0.0f}, 4500.0f),
        makeGpuQuery(5U, {0.0f, 10.05f, 0.0f}, {-1.0f, 0.0f, 0.0f}, 4500.0f),
    };

    std::vector<StratigraphicShellRaymarchResult> gpuResults;
    if (!dispatchStratigraphicShellRaymarchGpu(graphicsDevice, shellBlocks, queries, gpuResults) ||
        gpuResults.size() != queries.size()) {
        std::printf("[stratigraphic-shell] FAIL Metal SDL_GPU compute dispatch\n");
        return false;
    }

    float maximumCpuGpuDifference = 0.0f;
    bool exactDiscreteGpuParity = true;
    for (std::size_t queryIndex = 0U; queryIndex < queries.size(); ++queryIndex) {
        const StratigraphicShellRaymarchResult cpuReference = evaluateStratigraphicShellRaymarchReference(
            shellBlocks[queries[queryIndex].shellBlockIndex], toReferenceInput(queries[queryIndex]));
        maximumCpuGpuDifference =
            std::max(maximumCpuGpuDifference, computeMaximumResultDifference(gpuResults[queryIndex], cpuReference));
        if (gpuResults[queryIndex].hitHorizonIndex != cpuReference.hitHorizonIndex ||
            gpuResults[queryIndex].hitValid != cpuReference.hitValid) {
            exactDiscreteGpuParity = false;
        }
    }

    const AnalyticalStratifiedField bandAField =
        buildStratifiedWallAnalyticalField(baseBlock, {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, 24.0, 32.0);
    double maximumBandParityErrorMeters = 0.0;
    const std::array<float, 4U> expectedRecessionsMeters{0.0f, 2.0f, 6.0f, 0.0f};
    bool horizontalHitsValid = true;
    for (std::size_t index = 0U; index < 4U; ++index) {
        const glm::vec3 hitPosition = glm::vec3{gpuResults[index].hitPositionAndDisplacedDepthMeters};
        const double signedDistanceError =
            std::abs(evaluateAnalyticalStratifiedSignedDistanceMeters(bandAField, glm::dvec3(hitPosition)));
        const double recessionError = std::abs(static_cast<double>(hitPosition.x) + expectedRecessionsMeters[index]);
        maximumBandParityErrorMeters = std::max({maximumBandParityErrorMeters, signedDistanceError, recessionError});
        horizontalHitsValid = horizontalHitsValid && gpuResults[index].hitValid == 1U &&
                              gpuResults[index].hitHorizonIndex == index &&
                              glm::dot(glm::vec3{gpuResults[index].surfaceNormalAndShadowVisibility},
                                       glm::vec3{1.0f, 0.0f, 0.0f}) > 0.999f;
    }

    const double overhangErrorMeters =
        std::abs(static_cast<double>(gpuResults[4].hitPositionAndDisplacedDepthMeters.y) - 28.0);
    const bool overhangDownward =
        glm::dot(glm::vec3{gpuResults[4].surfaceNormalAndShadowVisibility}, glm::vec3{0.0f, -1.0f, 0.0f}) > 0.999f;
    const double benchErrorMeters =
        std::abs(static_cast<double>(gpuResults[5].hitPositionAndDisplacedDepthMeters.y) - 18.0);
    const bool benchUpward =
        glm::dot(glm::vec3{gpuResults[5].surfaceNormalAndShadowVisibility}, glm::vec3{0.0f, 1.0f, 0.0f}) > 0.999f;
    const bool shadowAndWetValid =
        gpuResults[6].surfaceNormalAndShadowVisibility.w < 0.15f &&
        gpuResults[7].surfaceNormalAndShadowVisibility.w > 0.95f &&
        std::abs(gpuResults[6].effectiveAlbedoAndRoughness.r - 0.34f * (1.0f - 0.60f * 0.85f)) < 1.0e-4f;
    const bool grazingAndBackfaceSafe =
        gpuResults[8].hitValid == 0U && gpuResults[8].hitPositionAndDisplacedDepthMeters.w == 0.0f &&
        gpuResults[9].hitValid == 0U && gpuResults[9].hitPositionAndDisplacedDepthMeters.w == 0.0f;
    const bool cleavageFlanksOpposite = gpuResults[10].surfaceNormalAndShadowVisibility.z < -0.10f &&
                                        gpuResults[11].surfaceNormalAndShadowVisibility.z > 0.10f &&
                                        std::abs(gpuResults[10].surfaceNormalAndShadowVisibility.z +
                                                 gpuResults[11].surfaceNormalAndShadowVisibility.z) < 1.0e-4f &&
                                        gpuResults[10].surfaceNormalAndShadowVisibility.y > 0.05f &&
                                        std::abs(gpuResults[12].surfaceNormalAndShadowVisibility.z) < 1.0e-3f &&
                                        gpuResults[12].surfaceNormalAndShadowVisibility.x > 0.99999f;
    const bool partingNotchPreserved =
        gpuResults[13].hitValid == 1U && gpuResults[13].hitPositionAndDisplacedDepthMeters.w > 0.35f;
    const bool zeroPopHandoff =
        gpuResults[14].shellFadeWeight == 0.0f && gpuResults[14].hitPositionAndDisplacedDepthMeters.w == 0.0f &&
        gpuResults[15].shellFadeWeight == 0.0f && gpuResults[15].hitPositionAndDisplacedDepthMeters.w == 0.0f &&
        evaluateStratigraphicShellDistanceFadeWeight(baseBlock, 3472.0f) > 0.45f &&
        evaluateStratigraphicShellDistanceFadeWeight(baseBlock, defaultBandBNearTransitionEndMeters) == 1.0f;
    const bool shadingOnlyZeroDepthOk =
        shadingOnlyZeroDepthBlock.shellDepthAndTransitionMeters.x == 0.0f && gpuResults[16].hitValid == 1U &&
        gpuResults[17].hitValid == 1U && gpuResults[17].hitPositionAndDisplacedDepthMeters.w == 0.0f &&
        gpuResults[17].surfaceNormalAndShadowVisibility.w == 1.0f &&
        std::abs(gpuResults[17].surfaceNormalAndShadowVisibility.z) > 0.05f && gpuResults[18].hitValid == 1U &&
        gpuResults[18].hitPositionAndDisplacedDepthMeters.w == 0.0f &&
        std::abs(gpuResults[18].surfaceNormalAndShadowVisibility.y) > 0.05f;

    const bool passed = exactDiscreteGpuParity && maximumCpuGpuDifference < 1.0e-6f && horizontalHitsValid &&
                        maximumBandParityErrorMeters < 0.05 && overhangErrorMeters < 0.05 && overhangDownward &&
                        benchErrorMeters < 0.05 && benchUpward && shadowAndWetValid && grazingAndBackfaceSafe &&
                        cleavageFlanksOpposite && partingNotchPreserved && zeroPopHandoff && shadingOnlyZeroDepthOk;
    std::printf("[stratigraphic-shell] Metal GPU parity | cpuGpuMaxDiff=%.2e wallErr=%.4f m overhangErr=%.4f m "
                "benchErr=%.4f m grazingSafe=%s cleavageOpposites=%s notchDepth=%.3f m zeroPop=%s\n",
                maximumCpuGpuDifference, maximumBandParityErrorMeters, overhangErrorMeters, benchErrorMeters,
                grazingAndBackfaceSafe ? "PASS" : "FAIL", cleavageFlanksOpposite ? "PASS" : "FAIL",
                gpuResults[13].hitPositionAndDisplacedDepthMeters.w, zeroPopHandoff ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
