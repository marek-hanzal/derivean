// Cohesive declarative composite archetype geometry channel table & weighted blending evaluator (304 lines):
// maps every RegionalArchetype, GeologicalStackRecipe, and RegionalArchetypeWeights blend onto simultaneous
// SDF substrate + sharp procedural GPU Meshlet + Surfel contributions without mutually exclusive enums.
#pragma once

#include "terrain-archetypes/constant/RegionalArchetypeCompositionTable.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/ArchetypeGeometryContributions.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::terrainArchetypes {

// Declarative base geometry channels for each canonical regional archetype before local physical-recipe modulation.
[[nodiscard]] constexpr ArchetypeGeometryContributions evaluateArchetypeGeometryContributions(
    ArchetypeIdentifier identifier) noexcept {
    switch (identifier) {
    case ArchetypeIdentifier::Fallback:
    case ArchetypeIdentifier::MoltenSilicateOcean:
    case ArchetypeIdentifier::LiquidWaterOcean:
        return ArchetypeGeometryContributions{
            .sdfContribution =
                ArchetypeSdfContribution{
                    .enabled = false,
                    .weight = 0.0f,
                    .carriesUnderlyingSubstrate = false,
                    .delegatesSharpSurfaceToMeshlets = false,
                },
            .meshletContribution = {},
            .surfelContribution = {},
        };
    case ArchetypeIdentifier::OrogenicFoldBelt:
        return ArchetypeGeometryContributions{
            .sdfContribution =
                ArchetypeSdfContribution{
                    .enabled = true,
                    .weight = 1.0f,
                    .carriesUnderlyingSubstrate = true,
                    .delegatesSharpSurfaceToMeshlets = false,
                },
            .meshletContribution = {},
            .surfelContribution =
                ArchetypeSurfelContribution{
                    .enabled = true,
                    .weight = 0.35f,
                    .maximumSlopeGradient = 0.55f,
                },
        };
    case ArchetypeIdentifier::StratifiedFluvialIncision:
        return ArchetypeGeometryContributions{
            .sdfContribution =
                ArchetypeSdfContribution{
                    .enabled = true,
                    .weight = 1.0f,
                    .carriesUnderlyingSubstrate = true,
                    .delegatesSharpSurfaceToMeshlets = false,
                },
            .meshletContribution = {},
            .surfelContribution =
                ArchetypeSurfelContribution{
                    .enabled = true,
                    .weight = 0.30f,
                    .maximumSlopeGradient = 0.45f,
                },
        };
    case ArchetypeIdentifier::GlacialCryosphereTrough:
        return ArchetypeGeometryContributions{
            .sdfContribution =
                ArchetypeSdfContribution{
                    .enabled = true,
                    .weight = 1.0f,
                    .carriesUnderlyingSubstrate = true,
                    .delegatesSharpSurfaceToMeshlets = false,
                },
            .meshletContribution = {},
            .surfelContribution =
                ArchetypeSurfelContribution{
                    .enabled = true,
                    .weight = 0.20f,
                    .maximumSlopeGradient = 0.42f,
                },
        };
    case ArchetypeIdentifier::JointedArenitePillarField:
        return ArchetypeGeometryContributions{
            .sdfContribution =
                ArchetypeSdfContribution{
                    .enabled = true,
                    .weight = 1.0f,
                    .carriesUnderlyingSubstrate = true,
                    .delegatesSharpSurfaceToMeshlets = false,
                },
            .meshletContribution = {},
            .surfelContribution =
                ArchetypeSurfelContribution{
                    .enabled = true,
                    .weight = 0.42f,
                    .maximumSlopeGradient = 0.50f,
                },
        };
    case ArchetypeIdentifier::CarbonateCascadeTerrace:
        return ArchetypeGeometryContributions{
            .sdfContribution =
                ArchetypeSdfContribution{
                    .enabled = true,
                    .weight = 1.0f,
                    .carriesUnderlyingSubstrate = true,
                    .delegatesSharpSurfaceToMeshlets = false,
                },
            .meshletContribution = {},
            .surfelContribution =
                ArchetypeSurfelContribution{
                    .enabled = true,
                    .weight = 0.65f,
                    .maximumSlopeGradient = 0.58f,
                },
        };
    case ArchetypeIdentifier::HumusCanopyFloor:
        return ArchetypeGeometryContributions{
            .sdfContribution =
                ArchetypeSdfContribution{
                    .enabled = true,
                    .weight = 1.0f,
                    .carriesUnderlyingSubstrate = true,
                    .delegatesSharpSurfaceToMeshlets = false,
                },
            .meshletContribution = {},
            .surfelContribution =
                ArchetypeSurfelContribution{
                    .enabled = true,
                    .weight = 1.0f,
                    .maximumSlopeGradient = 0.72f,
                },
        };
    case ArchetypeIdentifier::BolideImpactField:
        return ArchetypeGeometryContributions{
            .sdfContribution =
                ArchetypeSdfContribution{
                    .enabled = true,
                    .weight = 1.0f,
                    .carriesUnderlyingSubstrate = true,
                    .delegatesSharpSurfaceToMeshlets = false,
                },
            .meshletContribution = {},
            .surfelContribution =
                ArchetypeSurfelContribution{
                    .enabled = true,
                    .weight = 0.18f,
                    .maximumSlopeGradient = 0.40f,
                },
        };
    }
    return ArchetypeGeometryContributions{};
}

// Resolves full composite geometry output from a physical GeologicalStackRecipe: whenever columnar cooling-joint
// contraction is active, declaratively combines underlying SDF substrate + sharp prismatic GPU meshlets + surfels.
[[nodiscard]] inline ArchetypeGeometryContributions evaluateArchetypeGeometryContributions(
    const GeologicalStackRecipe& recipe,
    ArchetypeIdentifier baseIdentifier = ArchetypeIdentifier::OrogenicFoldBelt) noexcept {
    ArchetypeGeometryContributions contributions = evaluateArchetypeGeometryContributions(baseIdentifier);
    if (!contributions.sdfContribution.enabled) {
        contributions.sdfContribution.enabled = true;
        contributions.sdfContribution.weight = 1.0f;
        contributions.sdfContribution.carriesUnderlyingSubstrate = true;
    }

    const float columnarWeight = static_cast<float>(std::clamp(recipe.columnarCoolingJointWeight, 0.0, 1.0));
    if (columnarWeight > 0.15f) {
        const float cellRadiusMeters =
            static_cast<float>(std::clamp(recipe.columnarCoolingCellRadiusMeters, 0.25, 1.10));
        const float jointHalfWidthMeters = std::clamp(cellRadiusMeters * 0.028f, 0.011f, 0.018f);
        const float edgeBevelMeters =
            std::clamp(static_cast<float>(recipe.sharpEdgeBevelMeters) * 0.50f, 0.012f, 0.022f);
        const float fanTiltStrength = static_cast<float>(std::clamp(recipe.columnarCoolingFanTiltStrength, 0.0, 1.0));
        const float transverseSpacingMeters =
            static_cast<float>(std::clamp(recipe.columnarStepFractureSpacingMeters, 0.65, 2.80));

        contributions.sdfContribution.enabled = true;
        contributions.sdfContribution.carriesUnderlyingSubstrate = true;
        contributions.sdfContribution.delegatesSharpSurfaceToMeshlets = true;

        contributions.meshletContribution = ArchetypeMeshletContribution{
            .enabled = true,
            .mechanismKind = ProceduralMeshletMechanismKind::PrismaticCoolingColumns,
            .weight = columnarWeight,
            .cellRadiusMeters = cellRadiusMeters,
            .jointHalfWidthMeters = jointHalfWidthMeters,
            .edgeBevelMeters = edgeBevelMeters,
            .fanTiltStrength = fanTiltStrength,
            .transverseFractureSpacingMeters = transverseSpacingMeters,
            .maximumActivationDistanceMeters = 128.0f,
        };

        contributions.surfelContribution.enabled = true;
        contributions.surfelContribution.weight = std::max(contributions.surfelContribution.weight, 0.22f);
        contributions.surfelContribution.maximumSlopeGradient =
            std::min(contributions.surfelContribution.maximumSlopeGradient, 0.48f);
    }
    return contributions;
}

// Smoothly blends composite geometry contributions across multi-vector RegionalArchetypeWeights.
[[nodiscard]] inline ArchetypeGeometryContributions evaluateArchetypeGeometryContributions(
    const RegionalArchetypeWeights& regionalWeights) noexcept {
    if (regionalWeights.isFallback) {
        return evaluateArchetypeGeometryContributions(ArchetypeIdentifier::Fallback);
    }

    double totalWeight = 0.0;
    double sdfWeightSum = 0.0;
    double surfelWeightSum = 0.0;
    double surfelSlopeWeightedSum = 0.0;
    double surfelEnabledWeightSum = 0.0;
    bool anySubstrate = false;
    bool anyDelegatesSharp = false;

    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        const float weight = regionalWeights.weights[archetypeIdentifierIndex(identifier)];
        if (!std::isfinite(weight) || !(weight > 1.0e-5f)) {
            continue;
        }
        const double safeWeight = static_cast<double>(std::clamp(weight, 0.0f, 1.0f));
        const ArchetypeGeometryContributions single = evaluateArchetypeGeometryContributions(identifier);
        totalWeight += safeWeight;
        if (single.sdfContribution.enabled) {
            sdfWeightSum += safeWeight * static_cast<double>(single.sdfContribution.weight);
            anySubstrate = anySubstrate || single.sdfContribution.carriesUnderlyingSubstrate;
            anyDelegatesSharp = anyDelegatesSharp || single.sdfContribution.delegatesSharpSurfaceToMeshlets;
        }
        if (single.surfelContribution.enabled) {
            const double activeSurfelWeight = safeWeight * static_cast<double>(single.surfelContribution.weight);
            surfelWeightSum += activeSurfelWeight;
            surfelSlopeWeightedSum += safeWeight * static_cast<double>(single.surfelContribution.maximumSlopeGradient);
            surfelEnabledWeightSum += safeWeight;
        }
    }

    if (!(totalWeight > 1.0e-5)) {
        return evaluateArchetypeGeometryContributions(regionalWeights.primaryIdentifier);
    }

    const double inverseTotalWeight = 1.0 / totalWeight;
    const float normalizedSdfWeight = static_cast<float>(std::clamp(sdfWeightSum * inverseTotalWeight, 0.0, 1.0));
    const float normalizedSurfelWeight = static_cast<float>(std::clamp(surfelWeightSum * inverseTotalWeight, 0.0, 1.0));
    const float resolvedSurfelSlope =
        surfelEnabledWeightSum > 1.0e-5
            ? static_cast<float>(std::clamp(surfelSlopeWeightedSum / surfelEnabledWeightSum, 0.10, 1.50))
            : 0.65f;

    ArchetypeGeometryContributions blended{};
    blended.sdfContribution = ArchetypeSdfContribution{
        .enabled = normalizedSdfWeight > 1.0e-4f,
        .weight = normalizedSdfWeight,
        .carriesUnderlyingSubstrate = anySubstrate && (normalizedSdfWeight > 1.0e-4f),
        .delegatesSharpSurfaceToMeshlets = anyDelegatesSharp && (normalizedSdfWeight > 1.0e-4f),
    };
    blended.surfelContribution = ArchetypeSurfelContribution{
        .enabled = normalizedSurfelWeight > 1.0e-4f,
        .weight = normalizedSurfelWeight,
        .maximumSlopeGradient = resolvedSurfelSlope,
    };
    return blended;
}

// Evaluates blended composite geometry contributions incorporating authoritative physical column state (e.g., cooled
// mafic extrusive edifices activating hybrid SDF substrate + sharp prismatic cooling column meshlets + surfels).
[[nodiscard]] inline ArchetypeGeometryContributions evaluateArchetypeGeometryContributions(
    const RegionalArchetypeWeights& regionalWeights, const WorldArchetypeContext& worldContext) noexcept {
    ArchetypeGeometryContributions contributions = evaluateArchetypeGeometryContributions(regionalWeights);
    const ResolvedGeologicalStackRecipe resolvedRecipe =
        resolveArchetypeGeologicalStackRecipe(regionalWeights.primaryIdentifier, worldContext, regionalWeights);
    if (!resolvedRecipe.active) {
        return contributions;
    }

    const ArchetypeGeometryContributions recipeContributions =
        evaluateArchetypeGeometryContributions(resolvedRecipe.recipe, regionalWeights.primaryIdentifier);
    if (recipeContributions.meshletContribution.enabled) {
        contributions.sdfContribution.enabled = true;
        contributions.sdfContribution.weight =
            std::max(contributions.sdfContribution.weight, resolvedRecipe.activeWeight);
        contributions.sdfContribution.carriesUnderlyingSubstrate = true;
        contributions.sdfContribution.delegatesSharpSurfaceToMeshlets = true;

        contributions.meshletContribution = recipeContributions.meshletContribution;
        contributions.meshletContribution.weight =
            std::clamp(recipeContributions.meshletContribution.weight * resolvedRecipe.activeWeight, 0.0f, 1.0f);

        contributions.surfelContribution.enabled = true;
        contributions.surfelContribution.weight =
            std::max(contributions.surfelContribution.weight, recipeContributions.surfelContribution.weight);
        contributions.surfelContribution.maximumSlopeGradient =
            std::min(contributions.surfelContribution.maximumSlopeGradient,
                     recipeContributions.surfelContribution.maximumSlopeGradient);
    }
    return contributions;
}

} // namespace derivean::engine::terrainArchetypes
