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
// Ladeira & Price (1981) JointCleavageTensor (zero tile-local contour slicing, zero alternating synthetic bands, and
// horizonCount = 0 on unstratified massive crystalline or overburden-covered terrain).
[[nodiscard]] inline engine::breaklineMeshlets::CompiledStratigraphicShellBlock synthesizeTileStratigraphicShellBlock(
    const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, double planetRadiusMeters,
    double referenceEastMeters, double referenceSouthMeters, double minimumElevationMeters,
    double maximumElevationMeters, double maximumTileSlopeMagnitude,
    std::span<const BandBSampledNodeRecord> sampledNodes, bool& hasActiveShellBlockOut) {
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

    const glm::dvec3 beddingNormalChart = glm::normalize(
        glm::dvec3{-authoritativeStack.beddingDipGradientChart.x, 1.0, -authoritativeStack.beddingDipGradientChart.y});
    const glm::dvec3 beddingNormalWorld =
        glm::normalize(beddingNormalChart.x * explorer.east + beddingNormalChart.y * explorer.up +
                       beddingNormalChart.z * explorer.south);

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

    const float maximumRecessionMeters =
        static_cast<float>(std::clamp(3.5 * std::clamp(competenceRange * 2.5, 0.25, 1.0), 0.35, 3.5));
    const double meanBedThicknessMeters = totalActiveThicknessMeters / static_cast<double>(candidateCount);
    const JointCleavageTensor cleavageTensor = evaluateJointCleavageTensor(
        meanBedThicknessMeters, 0.5 * (minimumCompetence + maximumCompetence), meanDamageFraction,
        activeCandidates[0U].fabricCoherenceFraction, beddingNormalWorld, authoritativeStack.strikeWorldUnit,
        authoritativeStack.signedHorizontalConvergencePerSecond, 0.0);
    const auto projectWorldNormalToChart = [&](const glm::dvec3& worldUnit) noexcept -> glm::vec3 {
        const glm::dvec3 projected{glm::dot(worldUnit, explorer.east), glm::dot(worldUnit, explorer.up),
                                   glm::dot(worldUnit, explorer.south)};
        const double lengthValue = glm::length(projected);
        return lengthValue > 1.0e-8 ? glm::vec3(projected / lengthValue) : glm::vec3{0.0f, 1.0f, 0.0f};
    };

    const glm::vec3 primaryJointChart = projectWorldNormalToChart(cleavageTensor.primaryJointNormalUnit);
    const glm::vec3 secondaryJointChart = projectWorldNormalToChart(cleavageTensor.secondaryJointNormalUnit);
    const glm::vec3 beddingChart = projectWorldNormalToChart(cleavageTensor.beddingPlaneNormalUnit);
    const float jointAmplitudeMeters = static_cast<float>(std::clamp(0.08 + 0.32 * meanDamageFraction, 0.06, 0.45));
    const float partingNotchMeters = static_cast<float>(std::clamp(0.18 * maximumRecessionMeters, 0.05, 0.55));
    // StratigraphicShellRecession evaluates y_strat = y + dipZ*(x - x_ref) + dipW*(z - z_ref) and bedding normal
    // normalize(dipZ, 1, dipW), so dipZ/dipW store the negative horizon elevation slopes (-dh/dx, -dh/dz).
    shellBlock.referenceOriginAndDipGradients = {static_cast<float>(referenceEastMeters),
                                                 static_cast<float>(referenceSouthMeters),
                                                 static_cast<float>(-authoritativeStack.beddingDipGradientChart.x),
                                                 static_cast<float>(-authoritativeStack.beddingDipGradientChart.y)};
    shellBlock.shellDepthAndTransitionMeters = {maximumRecessionMeters, static_cast<float>(bandBMinimumDistanceMeters),
                                                static_cast<float>(bandBMinimumDistanceMeters + 800.0),
                                                static_cast<float>(bandBMaximumHalfExtentMeters - 6'000.0)};
    shellBlock.farTransitionAndElevationBoundsMeters = {
        static_cast<float>(bandBMaximumHalfExtentMeters),
        static_cast<float>(activeCandidates[0U].bottomElevationMeters),
        static_cast<float>(activeCandidates[candidateCount - 1U].topElevationMeters), 0.0f};
    shellBlock.horizonCount = candidateCount;
    shellBlock.cleavageFrame = JointCleavageFrame{
        .primaryJointNormalAndSpacingMeters = {primaryJointChart.x, primaryJointChart.y, primaryJointChart.z,
                                               static_cast<float>(
                                                   std::max(cleavageTensor.primaryJointSpacingMeters, 1.0))},
        .secondaryJointNormalAndSpacingMeters = {secondaryJointChart.x, secondaryJointChart.y, secondaryJointChart.z,
                                                 static_cast<float>(
                                                     std::max(cleavageTensor.secondaryJointSpacingMeters, 1.0))},
        .beddingPlaneNormalAndSpacingMeters = {beddingChart.x, beddingChart.y, beddingChart.z,
                                               static_cast<float>(
                                                   std::max(cleavageTensor.beddingPartingSpacingMeters, 1.0))},
        .cleavageModulationParameters = {jointAmplitudeMeters, partingNotchMeters,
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
                                                 maximumRecessionMeters * recessionRatio,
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
    hasActiveShellBlockOut = shellBlock.horizonCount >= 2U && shellBlock.shellDepthAndTransitionMeters.x > 1.0e-4f;
    return shellBlock;
}

} // namespace derivean::render::world::detail
