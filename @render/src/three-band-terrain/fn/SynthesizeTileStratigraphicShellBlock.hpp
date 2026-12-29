#pragma once

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"
#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "brittle-discontinuity/fn/EvaluateJointCleavageTensor.hpp"
#include "mesoscale-incision/fn/EvaluateHorizonMaterialProperties.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/BandBSampledNodeRecord.hpp"
#include "three-band-terrain/fn/BuildAuthoritativeShellHorizons.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::render::world::detail {

// Compiles a planet-anchored CompiledStratigraphicShellBlock directly from authoritative #572/#573 horizons and
// Ladeira & Price (1981) JointCleavageTensor (zero tile-local contour slicing, zero alternating synthetic bands,
// planet-fixed joint phase offsets, geometric recession strictly bounded by authoritative differential erosion / QEM
// simplification relief with 0.0 m on un-incised planar slopes, and horizonCount = 0 on unstratified crystalline rock).
[[nodiscard]] inline engine::breaklineMeshlets::CompiledStratigraphicShellBlock synthesizeTileStratigraphicShellBlock(
    const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, double planetRadiusMeters,
    double referenceEastMeters, double referenceSouthMeters, double minimumElevationMeters,
    double maximumElevationMeters, double maximumTileSlopeMagnitude,
    std::span<const BandBSampledNodeRecord> sampledNodes,
    const AuthoritativeBandBReliefResidual& authoritativeReliefResidual, bool& hasActiveShellBlockOut) {
    using namespace engine::breaklineMeshlets;
    using namespace engine::brittleDiscontinuity;
    using namespace engine::mesoscaleIncision;

    hasActiveShellBlockOut = false;
    CompiledStratigraphicShellBlock shellBlock{};
    const double tileReliefMeters = maximumElevationMeters - minimumElevationMeters;
    if (sampledNodes.empty() || tileReliefMeters < 8.0 || maximumTileSlopeMagnitude < 0.48) {
        return shellBlock;
    }

    float maximumSteepBedrockWeight = 0.0f;
    double meanDamageFraction = 0.0;
    double meanWetnessFraction = 0.0;
    for (const BandBSampledNodeRecord& node : sampledNodes) {
        const float exposedWeight =
            std::clamp(node.bareBedrockExposure * (1.0f - node.overburdenCoverFraction), 0.0f, 1.0f);
        maximumSteepBedrockWeight = std::max(maximumSteepBedrockWeight, exposedWeight);
        meanDamageFraction += static_cast<double>(node.brittleDamageFraction);
        meanWetnessFraction +=
            static_cast<double>(std::max(node.seepageWetnessFraction, node.opticalProperties.wetness));
    }
    const double inverseCount = 1.0 / static_cast<double>(sampledNodes.size());
    meanDamageFraction *= inverseCount;
    meanWetnessFraction *= inverseCount;
    if (maximumSteepBedrockWeight < 0.25f) {
        return shellBlock;
    }

    const AuthoritativeColumnHorizonStack authoritativeStack = resolveAuthoritativeBandBHorizonStack(
        explorer, planetary, planetRadiusMeters, referenceEastMeters, referenceSouthMeters);
    if (!authoritativeStack.hasLayeredStratigraphy || authoritativeStack.profile.horizonCount < 2U) {
        return shellBlock;
    }

    const glm::dvec3 centerDirectionUnit = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
        explorer, {referenceEastMeters / planetRadiusMeters, 1.0, referenceSouthMeters / planetRadiusMeters}));
    const glm::dvec3 localOutward = centerDirectionUnit;
    const glm::dvec3 rawLocalEast = explorer.east - localOutward * glm::dot(explorer.east, localOutward);
    const glm::dvec3 localEast = glm::length(rawLocalEast) > 1.0e-8 ? glm::normalize(rawLocalEast) : explorer.east;
    const glm::dvec3 localSouth = glm::normalize(glm::cross(localEast, localOutward));
    const glm::dvec3 beddingNormalWorld = authoritativeStack.beddingNormalWorldUnit;

    struct ActiveHorizonCandidate {
        double bottomElevationMeters = 0.0;
        double topElevationMeters = 0.0;
        double competenceFraction = 0.5;
        double cementationFraction = 0.5;
        double brittleDamageFraction = 0.0;
        double fabricCoherenceFraction = 0.5;
        double basalUnconformitySharpness = 0.5;
        glm::vec3 dryAlbedo{0.25f, 0.22f, 0.19f};
        float roughness = 0.84f;
    };

    std::array<ActiveHorizonCandidate, maximumStratigraphicShellHorizons> activeCandidates{};
    std::uint32_t candidateCount = 0U;
    double cursorElevationMeters = authoritativeStack.profile.baseElevationMeters;
    double maximumCompetence = 0.0;
    double minimumCompetence = 1.0;
    double totalActiveThicknessMeters = 0.0;

    for (std::uint32_t unitIndex = 0U; unitIndex < authoritativeStack.profile.horizonCount; ++unitIndex) {
        const StratifiedHorizonDescriptor& descriptor = authoritativeStack.profile.horizons[unitIndex];
        const double thicknessMeters = computeStratifiedHorizonThicknessMeters(descriptor);
        const double bottomElevationMeters = cursorElevationMeters;
        const double topElevationMeters = bottomElevationMeters + thicknessMeters;
        cursorElevationMeters = topElevationMeters;
        if (!(thicknessMeters > 1.0e-3) || candidateCount >= maximumStratigraphicShellHorizons) {
            continue;
        }
        const EvaluatedHorizonProperties properties = evaluateStratifiedHorizonProperties(
            descriptor, beddingNormalWorld, authoritativeStack.strikeWorldUnit,
            authoritativeStack.signedHorizontalConvergencePerSecond, meanDamageFraction, 0.0, 1'000.0, 1.0e-3, 9.81);
        glm::vec3 dryAlbedo{0.24f, 0.21f, 0.18f};
        float roughness = 0.84f;
        evaluateUniformConstituentOpticalProperties(descriptor, sampledNodes[0U].bedrockSubstrateAlbedo, dryAlbedo,
                                                    roughness);
        activeCandidates[candidateCount++] = ActiveHorizonCandidate{
            .bottomElevationMeters = bottomElevationMeters,
            .topElevationMeters = topElevationMeters,
            .competenceFraction = properties.competenceFraction,
            .cementationFraction = properties.effectiveCementationFraction,
            .brittleDamageFraction = properties.effectiveBrittleDamageFraction,
            .fabricCoherenceFraction = static_cast<double>(descriptor.fabricCoherenceFraction),
            .basalUnconformitySharpness = static_cast<double>(descriptor.basalUnconformitySharpness),
            .dryAlbedo = dryAlbedo,
            .roughness = roughness,
        };
        maximumCompetence = std::max(maximumCompetence, properties.competenceFraction);
        minimumCompetence = std::min(minimumCompetence, properties.competenceFraction);
        totalActiveThicknessMeters += thicknessMeters;
    }

    const double competenceRange = maximumCompetence - minimumCompetence;
    if (candidateCount < 2U || competenceRange < 0.04) {
        return shellBlock;
    }

    const double authoritativeReliefEnvelopeMeters =
        std::max(authoritativeReliefResidual.steepWallSimplificationResidualMeters,
                 authoritativeReliefResidual.mesoscaleDifferentialErosionMeters);
    const float authoritativeBudgetMeters = authoritativeReliefEnvelopeMeters > 1.0e-3
                                                ? static_cast<float>(std::min(authoritativeReliefEnvelopeMeters, 3.5))
                                                : 0.0f;
    const float partingNotchMeters = authoritativeBudgetMeters > 1.0e-3f ? (0.15f * authoritativeBudgetMeters) : 0.0f;
    const float maximumHorizonRecessionMeters = std::max(0.0f, authoritativeBudgetMeters - partingNotchMeters);
    const double meanBedThicknessMeters = totalActiveThicknessMeters / static_cast<double>(candidateCount);
    const JointCleavageTensor cleavageTensor =
        authoritativeStack.columnCleavageAnchor.valid
            ? authoritativeStack.columnCleavageAnchor.cleavageTensor
            : evaluateJointCleavageTensor(meanBedThicknessMeters, 0.5 * (minimumCompetence + maximumCompetence),
                                          meanDamageFraction, activeCandidates[0U].fabricCoherenceFraction,
                                          beddingNormalWorld, authoritativeStack.strikeWorldUnit,
                                          authoritativeStack.signedHorizontalConvergencePerSecond, 0.0);
    const glm::dvec3 anchorColumnDirectionUnit = authoritativeStack.columnCleavageAnchor.valid
                                                     ? authoritativeStack.columnCleavageAnchor.columnDirectionUnit
                                                     : centerDirectionUnit;
    // Cancellation-free tangential chord displacement relative to the planet-fixed Voronoi column center eliminates
    // radial dot cancellation (dot(R*u, n) == 0 on horizontal strata) across shifted quadtree tile centers.
    const glm::dvec3 anchorDisplacementMeters = (centerDirectionUnit - anchorColumnDirectionUnit) * planetRadiusMeters;
    const auto projectColumnJointToLocalChart = [&](const glm::dvec3& worldNormalUnit, double physicalSpacingMeters,
                                                    float& phaseOffsetOut) noexcept -> glm::vec4 {
        const double safeSpacingMeters = std::max(physicalSpacingMeters, 1.0);
        const double rawCycles = glm::dot(anchorDisplacementMeters, worldNormalUnit) / safeSpacingMeters;
        const double fractionalPhase = rawCycles - std::floor(rawCycles);
        const float phaseFloat = static_cast<float>(fractionalPhase);
        phaseOffsetOut = (std::isfinite(phaseFloat) && phaseFloat >= 0.0f && phaseFloat < 1.0f) ? phaseFloat : 0.0f;
        const glm::dvec3 rawProjected{glm::dot(worldNormalUnit, localEast),
                                      glm::dot(worldNormalUnit, anchorColumnDirectionUnit),
                                      glm::dot(worldNormalUnit, localSouth)};
        const double projectedLength = glm::length(rawProjected);
        if (!(projectedLength > 1.0e-8)) {
            return glm::vec4{0.0f, 1.0f, 0.0f, static_cast<float>(safeSpacingMeters)};
        }
        const glm::dvec3 unitProjected = rawProjected / projectedLength;
        const double effectiveSpacingMeters = std::max(safeSpacingMeters / projectedLength, 1.0e-3);
        return glm::vec4{static_cast<float>(unitProjected.x), static_cast<float>(unitProjected.y),
                         static_cast<float>(unitProjected.z), static_cast<float>(effectiveSpacingMeters)};
    };
    const auto projectWorldNormalToLocalChart = [&](const glm::dvec3& worldUnit) noexcept -> glm::vec3 {
        const glm::dvec3 projected{glm::dot(worldUnit, localEast), glm::dot(worldUnit, localOutward),
                                   glm::dot(worldUnit, localSouth)};
        const double lengthValue = glm::length(projected);
        return lengthValue > 1.0e-8 ? glm::vec3(projected / lengthValue) : glm::vec3{0.0f, 1.0f, 0.0f};
    };

    float primaryAnchorPhaseOffset = 0.0f;
    float secondaryAnchorPhaseOffset = 0.0f;
    const glm::vec4 primaryJointChartAndSpacing = projectColumnJointToLocalChart(
        cleavageTensor.primaryJointNormalUnit, cleavageTensor.primaryJointSpacingMeters, primaryAnchorPhaseOffset);
    const glm::vec4 secondaryJointChartAndSpacing =
        projectColumnJointToLocalChart(cleavageTensor.secondaryJointNormalUnit,
                                       cleavageTensor.secondaryJointSpacingMeters, secondaryAnchorPhaseOffset);
    const glm::vec3 beddingChart = projectWorldNormalToLocalChart(cleavageTensor.beddingPlaneNormalUnit);
    const float jointShadingAmplitudeMeters =
        static_cast<float>(std::clamp(0.08 + 0.32 * meanDamageFraction, 0.06, 0.45));
    // StratigraphicShellRecession evaluates y_strat = y + dipZ*(x - x_ref) + dipW*(z - z_ref) and bedding normal
    // normalize(dipZ, 1, dipW), so dipZ/dipW store the negative horizon elevation slopes (-dh/dx, -dh/dz).
    shellBlock.referenceOriginAndDipGradients = {static_cast<float>(referenceEastMeters),
                                                 static_cast<float>(referenceSouthMeters),
                                                 static_cast<float>(-authoritativeStack.beddingDipGradientChart.x),
                                                 static_cast<float>(-authoritativeStack.beddingDipGradientChart.y)};
    shellBlock.shellDepthAndTransitionMeters = {0.0f, defaultBandAMaximumDistanceMeters,
                                                defaultBandBNearTransitionEndMeters,
                                                defaultBandBFarTransitionStartMeters};
    shellBlock.farTransitionAndElevationBoundsMeters = {
        defaultBandBMaximumDistanceMeters, static_cast<float>(activeCandidates[0U].bottomElevationMeters),
        static_cast<float>(activeCandidates[candidateCount - 1U].topElevationMeters), 0.0f};
    shellBlock.horizonCount = candidateCount;
    shellBlock.blockFlags = stratigraphicShellBlockFlagShadingOnlyCleavageNormals;
    shellBlock.primaryJointAnchorPhaseOffset = primaryAnchorPhaseOffset;
    shellBlock.secondaryJointAnchorPhaseOffset = secondaryAnchorPhaseOffset;
    shellBlock.cleavageFrame = JointCleavageFrame{
        .primaryJointNormalAndSpacingMeters = primaryJointChartAndSpacing,
        .secondaryJointNormalAndSpacingMeters = secondaryJointChartAndSpacing,
        .beddingPlaneNormalAndSpacingMeters = {beddingChart.x, beddingChart.y, beddingChart.z,
                                               static_cast<float>(
                                                   std::max(cleavageTensor.beddingPartingSpacingMeters, 1.0))},
        .cleavageModulationParameters = {jointShadingAmplitudeMeters, partingNotchMeters,
                                         static_cast<float>(std::clamp(0.25 + 0.65 * meanDamageFraction, 0.2, 0.9)),
                                         static_cast<float>(std::clamp(0.15 + 0.45 * meanDamageFraction, 0.1, 0.6))},
    };

    const float wetness = static_cast<float>(std::clamp(meanWetnessFraction, 0.0, 1.0));
    const double competenceDenominator = std::max(maximumCompetence, 0.25);
    for (std::uint32_t horizonIndex = 0U; horizonIndex < candidateCount; ++horizonIndex) {
        const ActiveHorizonCandidate& candidate = activeCandidates[horizonIndex];
        const float recessionRatio = static_cast<float>(
            std::clamp((maximumCompetence - candidate.competenceFraction) / competenceDenominator, 0.0, 1.0));
        shellBlock.horizons[horizonIndex] = StratigraphicHorizonRecord{
            .elevationRecessionAndCementation = {static_cast<float>(candidate.bottomElevationMeters),
                                                 static_cast<float>(candidate.topElevationMeters),
                                                 maximumHorizonRecessionMeters * recessionRatio,
                                                 static_cast<float>(candidate.cementationFraction)},
            .dryReflectanceAndRoughness = {candidate.dryAlbedo.x, candidate.dryAlbedo.y, candidate.dryAlbedo.z,
                                           candidate.roughness},
            .wetnessDamageAndSharpness = {std::clamp(0.45f * wetness, 0.0f, 0.55f), wetness,
                                          static_cast<float>(candidate.brittleDamageFraction),
                                          static_cast<float>(
                                              std::clamp(candidate.basalUnconformitySharpness, 0.2, 0.95))},
        };
    }

    shellBlock = sanitizeCompiledStratigraphicShellBlock(shellBlock);
    hasActiveShellBlockOut = shellBlock.horizonCount >= 2U;
    return shellBlock;
}

} // namespace derivean::render::world::detail
