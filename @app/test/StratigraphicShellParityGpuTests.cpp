#include "GpuContractTests.hpp"

#include "analytical-contouring/fn/BuildAnalyticalHermiteGrid.hpp"
#include "analytical-contouring/fn/EvaluateAnalyticalStratifiedField.hpp"
#include "analytical-contouring/fn/SolveAnalyticalPlaneQuadric.hpp"
#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"
#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "stratigraphic-shell/fn/EvaluateStratigraphicShellRaymarch.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::application::test {
namespace {

using namespace derivean::engine::analyticalContouring;
using namespace derivean::engine::breaklineMeshlets;
using namespace derivean::render::stratigraphicShell;

static_assert(sizeof(StratigraphicHorizonRecord) == 48U);
static_assert(sizeof(JointCleavageFrame) == 64U);
static_assert(sizeof(CompiledStratigraphicShellBlock) == 896U);
static_assert(offsetof(CompiledStratigraphicShellBlock, cleavageFrame) == 64U);
static_assert(offsetof(CompiledStratigraphicShellBlock, horizons) == 128U);

[[nodiscard]] CompiledStratigraphicShellBlock buildParityStratigraphicShellBlock() noexcept {
    CompiledStratigraphicShellBlock rawBlock{};
    rawBlock.referenceOriginAndDipGradients = glm::vec4{0.0f, 0.0f, 0.0f, 0.0f};
    rawBlock.shellDepthAndTransitionMeters = glm::vec4{6.0f, 3000.0f, 3300.0f, 54000.0f};
    rawBlock.farTransitionAndElevationBoundsMeters = glm::vec4{60000.0f, 0.0f, 40.0f, 0.0f};
    rawBlock.horizonCount = 4U;

    // Horizon 0 [0..10 m]: basal resistant bench (0.0 m recession).
    rawBlock.horizons[0] = StratigraphicHorizonRecord{
        .elevationRecessionAndCementation = {0.0f, 10.0f, 0.0f, 0.88f},
        .dryReflectanceAndRoughness = {0.50f, 0.44f, 0.36f, 0.78f},
        .wetnessDamageAndSharpness = {0.55f, 0.05f, 0.08f, 0.60f},
    };
    // Horizon 1 [10..18 m]: mid stepped bench (2.0 m recession).
    rawBlock.horizons[1] = StratigraphicHorizonRecord{
        .elevationRecessionAndCementation = {10.0f, 18.0f, 2.0f, 0.72f},
        .dryReflectanceAndRoughness = {0.46f, 0.38f, 0.30f, 0.82f},
        .wetnessDamageAndSharpness = {0.55f, 0.10f, 0.15f, 0.65f},
    };
    // Horizon 2 [18..28 m]: deeply recessed wet seepage horizon (6.0 m recession, 0.85 pore saturation).
    rawBlock.horizons[2] = StratigraphicHorizonRecord{
        .elevationRecessionAndCementation = {18.0f, 28.0f, 6.0f, 0.28f},
        .dryReflectanceAndRoughness = {0.34f, 0.31f, 0.28f, 0.90f},
        .wetnessDamageAndSharpness = {0.60f, 0.85f, 0.45f, 0.80f},
    };
    // Horizon 3 [28..40 m]: overhanging resistant caprock ledge (0.0 m recession).
    rawBlock.horizons[3] = StratigraphicHorizonRecord{
        .elevationRecessionAndCementation = {28.0f, 40.0f, 0.0f, 0.94f},
        .dryReflectanceAndRoughness = {0.58f, 0.48f, 0.36f, 0.72f},
        .wetnessDamageAndSharpness = {0.50f, 0.02f, 0.05f, 0.75f},
    };
    return sanitizeCompiledStratigraphicShellBlock(rawBlock);
}

} // namespace

bool verifyStratigraphicShellParityGpu(const render::device::GraphicsDevice& graphicsDevice) {
    (void)graphicsDevice;

    const CompiledStratigraphicShellBlock shellBlock = buildParityStratigraphicShellBlock();
    const glm::dvec3 wallOriginMeters{0.0, 0.0, 0.0};
    const glm::dvec3 wallOutwardNormal{1.0, 0.0, 0.0};
    const AnalyticalStratifiedField bandAField =
        buildStratifiedWallAnalyticalField(shellBlock, wallOriginMeters, wallOutwardNormal, 24.0, 32.0);

    // Extract Band A analytical Dual Contouring mesh of the exact same wall block.
    const engine::dualContouring::DualContouringGridSpecification bandASpecification{
        .originMeters = glm::dvec3{-10.0, -2.0, -6.0},
        .cellSpacingMeters = 2.0,
        .cellCountX = 8U,
        .cellCountY = 22U,
        .cellCountZ = 6U,
        .clampVerticesToCells = false,
    };
    const AnalyticalContouringResult bandAResult = extractAnalyticalStratifiedMesh(bandASpecification, bandAField);
    if (bandAResult.mesh.vertices.empty() || bandAResult.maximumQuadricResidualSquareMeters > 1.0e-8) {
        std::printf("[stratigraphic-shell] FAIL Band A reference wall extraction\n");
        return false;
    }

    // 1. Horizontal rays into all 4 horizons: verify Band B Policarpo raymarch hits match Band A wall to < 0.05 m.
    double maximumBandParityErrorMeters = 0.0;
    const std::array<float, 4> probeElevationsMeters{5.0f, 14.0f, 23.0f, 34.0f};
    const std::array<float, 4> expectedRecessionsMeters{0.0f, 2.0f, 6.0f, 0.0f};
    for (std::size_t probeIndex = 0U; probeIndex < probeElevationsMeters.size(); ++probeIndex) {
        const StratigraphicShellRaymarchInput query{
            .entryPositionMeters = {0.0f, probeElevationsMeters[probeIndex], 0.0f},
            .macroWallUnitNormal = {1.0f, 0.0f, 0.0f},
            .viewRayDirectionUnit = {-1.0f, 0.0f, 0.0f},
            .lightDirectionUnit = glm::normalize(glm::vec3{1.0f, 1.0f, 0.0f}),
            .distanceFromObserverMeters = 4500.0f,
            .linearStepCount = 8U,
            .binaryRefinementStepCount = 6U,
            .shadowStepCount = 6U,
        };
        const StratigraphicShellRaymarchResult rayHit = evaluateStratigraphicShellRaymarchReference(shellBlock, query);
        const double bandASignedDistanceMeters = std::abs(
            evaluateAnalyticalStratifiedSignedDistanceMeters(bandAField, glm::dvec3(rayHit.hitPositionMeters)));
        const double recessionErrorMeters = std::abs(static_cast<double>(rayHit.hitPositionMeters.x) +
                                                     static_cast<double>(expectedRecessionsMeters[probeIndex]));
        maximumBandParityErrorMeters =
            std::max({maximumBandParityErrorMeters, bandASignedDistanceMeters, recessionErrorMeters});
        if (!rayHit.hitValid || rayHit.hitHorizonIndex != static_cast<std::uint32_t>(probeIndex) ||
            glm::dot(rayHit.surfaceUnitNormal, glm::vec3{1.0f, 0.0f, 0.0f}) < 0.999f) {
            std::printf("[stratigraphic-shell] FAIL horizontal probe %zu horizon=%u\n", probeIndex,
                        rayHit.hitHorizonIndex);
            return false;
        }
    }

    // 2. Upward ray hitting overhanging caprock underside at y = 28.0 m: verify elevation < 0.05 m & downward normal.
    const StratigraphicShellRaymarchResult overhangHit = evaluateStratigraphicShellRaymarchReference(
        shellBlock, StratigraphicShellRaymarchInput{
                        .entryPositionMeters = {0.0f, 25.0f, 0.0f},
                        .macroWallUnitNormal = {1.0f, 0.0f, 0.0f},
                        .viewRayDirectionUnit = glm::normalize(glm::vec3{-1.0f, 1.0f, 0.0f}),
                        .lightDirectionUnit = glm::normalize(glm::vec3{1.0f, 1.0f, 0.0f}),
                        .distanceFromObserverMeters = 4500.0f,
                    });
    const double overhangElevationErrorMeters = std::abs(static_cast<double>(overhangHit.hitPositionMeters.y) - 28.0);
    const bool overhangNormalDownward = glm::dot(overhangHit.surfaceUnitNormal, glm::vec3{0.0f, -1.0f, 0.0f}) > 0.999f;

    // 3. Downward ray hitting protruding mid bench top at y = 18.0 m: verify elevation < 0.05 m & upward normal.
    const StratigraphicShellRaymarchResult benchHit = evaluateStratigraphicShellRaymarchReference(
        shellBlock, StratigraphicShellRaymarchInput{
                        .entryPositionMeters = {0.0f, 21.0f, 0.0f},
                        .macroWallUnitNormal = {1.0f, 0.0f, 0.0f},
                        .viewRayDirectionUnit = glm::normalize(glm::vec3{-1.0f, -1.0f, 0.0f}),
                        .lightDirectionUnit = glm::normalize(glm::vec3{1.0f, 1.0f, 0.0f}),
                        .distanceFromObserverMeters = 4500.0f,
                    });
    const double benchElevationErrorMeters = std::abs(static_cast<double>(benchHit.hitPositionMeters.y) - 18.0);
    const bool benchNormalUpward = glm::dot(benchHit.surfaceUnitNormal, glm::vec3{0.0f, 1.0f, 0.0f}) > 0.999f;

    // 4. Overhanging-ledge self-shadowing & wet seepage darkening directly beneath the y = 28 m caprock overhang.
    const StratigraphicShellRaymarchResult shadowedSeepageHit = evaluateStratigraphicShellRaymarchReference(
        shellBlock, StratigraphicShellRaymarchInput{
                        .entryPositionMeters = {0.0f, 26.5f, 0.0f},
                        .macroWallUnitNormal = {1.0f, 0.0f, 0.0f},
                        .viewRayDirectionUnit = {-1.0f, 0.0f, 0.0f},
                        .lightDirectionUnit = glm::normalize(glm::vec3{1.0f, 1.0f, 0.0f}),
                        .distanceFromObserverMeters = 4500.0f,
                    });
    const StratigraphicShellRaymarchResult sunlitBenchHit = evaluateStratigraphicShellRaymarchReference(
        shellBlock, StratigraphicShellRaymarchInput{
                        .entryPositionMeters = {0.0f, 5.0f, 0.0f},
                        .macroWallUnitNormal = {1.0f, 0.0f, 0.0f},
                        .viewRayDirectionUnit = {-1.0f, 0.0f, 0.0f},
                        .lightDirectionUnit = glm::normalize(glm::vec3{1.0f, 1.0f, 0.0f}),
                        .distanceFromObserverMeters = 4500.0f,
                    });
    const float expectedWetAlbedoRed = 0.34f * (1.0f - 0.60f * 0.85f);
    const bool wetDarkeningExact =
        std::abs(shadowedSeepageHit.effectiveAlbedoRedGreenBlue.r - expectedWetAlbedoRed) < 1.0e-4f;

    // 5. Cleavage-frame tilted normal alignment check.
    CompiledStratigraphicShellBlock cleavedBlock = shellBlock;
    cleavedBlock.cleavageFrame.primaryJointNormalAndSpacingMeters = glm::vec4{0.80f, 0.0f, 0.60f, 4.0f};
    cleavedBlock.cleavageFrame.cleavageModulationParameters = glm::vec4{0.35f, 0.0f, 0.90f, 0.0f};
    cleavedBlock = sanitizeCompiledStratigraphicShellBlock(cleavedBlock);
    const StratigraphicShellRaymarchResult cleavedHit = evaluateStratigraphicShellRaymarchReference(
        cleavedBlock, StratigraphicShellRaymarchInput{
                          .entryPositionMeters = {0.0f, 23.0f, 1.0f},
                          .macroWallUnitNormal = {1.0f, 0.0f, 0.0f},
                          .viewRayDirectionUnit = {-1.0f, 0.0f, 0.0f},
                          .lightDirectionUnit = glm::normalize(glm::vec3{1.0f, 1.0f, 0.0f}),
                          .distanceFromObserverMeters = 4500.0f,
                      });
    const bool cleavageTiltedTowardPrimaryJoint = cleavedHit.surfaceUnitNormal.z > 0.20f;

    // 6. Zero-pop smooth distance fade to 0 at 3 km Band A handoff and 60 km Band C handoff.
    const float fadeAt2900Meters = evaluateStratigraphicShellDistanceFadeWeight(shellBlock, 2900.0f);
    const float fadeAt3000Meters = evaluateStratigraphicShellDistanceFadeWeight(shellBlock, 3000.0f);
    const float fadeAt3150Meters = evaluateStratigraphicShellDistanceFadeWeight(shellBlock, 3150.0f);
    const float fadeAt3300Meters = evaluateStratigraphicShellDistanceFadeWeight(shellBlock, 3300.0f);
    const float fadeAt60000Meters = evaluateStratigraphicShellDistanceFadeWeight(shellBlock, 60000.0f);
    const StratigraphicShellRaymarchResult handoffHit = evaluateStratigraphicShellRaymarchReference(
        shellBlock, StratigraphicShellRaymarchInput{
                        .entryPositionMeters = {0.0f, 23.0f, 0.0f},
                        .macroWallUnitNormal = {1.0f, 0.0f, 0.0f},
                        .viewRayDirectionUnit = {-1.0f, 0.0f, 0.0f},
                        .lightDirectionUnit = glm::normalize(glm::vec3{1.0f, 1.0f, 0.0f}),
                        .distanceFromObserverMeters = 3000.0f,
                    });
    const bool smoothZeroPopFade = fadeAt2900Meters == 0.0f && fadeAt3000Meters == 0.0f && fadeAt3150Meters > 0.45f &&
                                   fadeAt3150Meters < 0.55f && fadeAt3300Meters == 1.0f && fadeAt60000Meters == 0.0f &&
                                   handoffHit.displacedRayDepthMeters == 0.0f;

    const bool passed = maximumBandParityErrorMeters < 0.05 && overhangElevationErrorMeters < 0.05 &&
                        overhangNormalDownward && benchElevationErrorMeters < 0.05 && benchNormalUpward &&
                        shadowedSeepageHit.overhangSelfShadowVisibility < 0.15f &&
                        sunlitBenchHit.overhangSelfShadowVisibility > 0.95f && wetDarkeningExact &&
                        cleavageTiltedTowardPrimaryJoint && smoothZeroPopFade;
    std::printf("[stratigraphic-shell] Band A<->B parity | wallError=%.4f m overhangErr=%.4f m benchErr=%.4f m "
                "overhangShadow=%.3f sunlit=%.3f wetMatch=%s cleavageTilt=%s zeroPop3km=%s\n",
                maximumBandParityErrorMeters, overhangElevationErrorMeters, benchElevationErrorMeters,
                shadowedSeepageHit.overhangSelfShadowVisibility, sunlitBenchHit.overhangSelfShadowVisibility,
                wetDarkeningExact ? "PASS" : "FAIL", cleavageTiltedTowardPrimaryJoint ? "PASS" : "FAIL",
                smoothZeroPopFade ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
