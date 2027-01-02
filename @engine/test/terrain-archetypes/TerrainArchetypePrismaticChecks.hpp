#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeGeometryContributions.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <cstdio>
#include <set>

namespace derivean::engine::test::detail {

// Verifies Issue #606 Pass 4b data-driven columnar cooling-joint activation, sedimentary/molten suppression,
// faceted polyhedral block & 2-12 m megablock recipe parameters, and bounded quantization cardinality.
[[nodiscard]] inline bool verifyPrismaticCoolingAndMegablockRecipeInvariants() {
    using namespace terrainArchetypes;

    WorldArchetypeContext cooledMaficOutcrop{};
    cooledMaficOutcrop.unitDirection = core::normalizeVector(core::Vector3Double{0.58, 0.44, 0.68});
    cooledMaficOutcrop.planetRadiusMeters = defaultPlanetRadiusMeters;
    cooledMaficOutcrop.elevationMeters = 1'950.0;
    cooledMaficOutcrop.crustalTotalThicknessMeters = 42'000.0;
    cooledMaficOutcrop.basaltFraction = 0.82;
    cooledMaficOutcrop.felsicFraction = 0.18;
    cooledMaficOutcrop.carbonateFraction = 0.0;
    cooledMaficOutcrop.extrusiveEdificeThicknessMeters = 620.0;
    cooledMaficOutcrop.surfaceTemperatureKelvin = 283.0;
    cooledMaficOutcrop.brittleDamage = 0.48;
    const RegionalArchetypeWeights maficWeights = evaluateRegionalArchetype(cooledMaficOutcrop);
    const ResolvedGeologicalStackRecipe maficRecipe =
        resolveArchetypeGeologicalStackRecipe(maficWeights.primaryIdentifier, cooledMaficOutcrop, maficWeights);

    WorldArchetypeContext buriedSedimentaryOutcrop = cooledMaficOutcrop;
    buriedSedimentaryOutcrop.coarseSiliciclasticThicknessMeters = 120.0;
    buriedSedimentaryOutcrop.fineSiliciclasticThicknessMeters = 80.0;
    buriedSedimentaryOutcrop.sedimentLithificationFraction = 0.85;
    const ResolvedGeologicalStackRecipe buriedRecipe = resolveArchetypeGeologicalStackRecipe(
        ArchetypeIdentifier::StratifiedFluvialIncision, buriedSedimentaryOutcrop,
        RegionalArchetypeWeights{.primaryIdentifier = ArchetypeIdentifier::StratifiedFluvialIncision,
                                 .weights = {0.0f, 0.0f, 0.0f, 0.0f, 1.0f},
                                 .isFallback = false});

    WorldArchetypeContext moltenOutcrop = cooledMaficOutcrop;
    moltenOutcrop.surfaceTemperatureKelvin = 1'420.0;
    moltenOutcrop.surfaceLiquidFraction = 0.65;
    const ResolvedGeologicalStackRecipe moltenCoolingCheck = resolveArchetypeGeologicalStackRecipe(
        ArchetypeIdentifier::OrogenicFoldBelt, moltenOutcrop,
        RegionalArchetypeWeights{.primaryIdentifier = ArchetypeIdentifier::OrogenicFoldBelt,
                                 .weights = {0.0f, 0.0f, 0.0f, 1.0f},
                                 .isFallback = false});

    if (!maficRecipe.active || maficRecipe.recipe.columnarCoolingJointWeight < 0.90 ||
        maficRecipe.recipe.columnarCoolingCellRadiusMeters < 0.28 ||
        maficRecipe.recipe.columnarCoolingCellRadiusMeters > 1.10 ||
        maficRecipe.recipe.columnarStepFractureSpacingMeters <= 0.0 ||
        maficRecipe.recipe.facetedPolyhedralBlockWeight < 0.70 || maficRecipe.recipe.embeddedMegablockWeight != 0.0 ||
        buriedRecipe.recipe.columnarCoolingJointWeight > 1.0e-6 ||
        moltenCoolingCheck.recipe.columnarCoolingJointWeight > 1.0e-6) {
        std::fprintf(stderr,
                     "[FAIL] PrismaticChecks: Pass 4b data-driven modulation failed "
                     "(mafic=%.2f radius=%.2f step=%.2f faceted=%.2f megablock=%.2f buried=%.2f molten=%.2f)\n",
                     maficRecipe.recipe.columnarCoolingJointWeight, maficRecipe.recipe.columnarCoolingCellRadiusMeters,
                     maficRecipe.recipe.columnarStepFractureSpacingMeters,
                     maficRecipe.recipe.facetedPolyhedralBlockWeight, maficRecipe.recipe.embeddedMegablockWeight,
                     buriedRecipe.recipe.columnarCoolingJointWeight,
                     moltenCoolingCheck.recipe.columnarCoolingJointWeight);
        return false;
    }

    // Verify quantization keeps unique interned weight levels compact (<= 17 levels across 200 continuous samples).
    std::set<double> distinctWeights;
    for (int sampleIndex = 0; sampleIndex < 200; ++sampleIndex) {
        WorldArchetypeContext sweep = cooledMaficOutcrop;
        sweep.basaltFraction = 0.40 + 0.55 * (static_cast<double>(sampleIndex) / 199.0);
        sweep.felsicFraction = 1.0 - sweep.basaltFraction;
        const ResolvedGeologicalStackRecipe sweptRecipe = resolveArchetypeGeologicalStackRecipe(
            ArchetypeIdentifier::OrogenicFoldBelt, sweep,
            RegionalArchetypeWeights{.primaryIdentifier = ArchetypeIdentifier::OrogenicFoldBelt,
                                     .weights = {0.0f, 0.0f, 0.0f, 1.0f},
                                     .isFallback = false});
        distinctWeights.insert(sweptRecipe.recipe.columnarCoolingJointWeight);
    }
    if (distinctWeights.size() > 17U) {
        std::fprintf(stderr, "[FAIL] PrismaticChecks: columnar weight quantization exceeded 17 levels (%zu)\n",
                     distinctWeights.size());
        return false;
    }

    // Verify Issue #665 declarative composite geometry channels (SDF + sharp procedural Meshlets + Surfels)
    // and smooth multi-archetype weight blending with zero mutually exclusive SDF-vs-Mesh enum restriction.
    const ArchetypeGeometryContributions fallbackGeometry =
        evaluateArchetypeGeometryContributions(ArchetypeIdentifier::Fallback);
    const ArchetypeGeometryContributions oceanGeometry =
        evaluateArchetypeGeometryContributions(ArchetypeIdentifier::LiquidWaterOcean);
    const ArchetypeGeometryContributions forestGeometry =
        evaluateArchetypeGeometryContributions(ArchetypeIdentifier::HumusCanopyFloor);
    const ArchetypeGeometryContributions prismaticHybrid =
        evaluateArchetypeGeometryContributions(maficWeights, cooledMaficOutcrop);
    const ArchetypeGeometryContributions buriedSedimentary = evaluateArchetypeGeometryContributions(
        RegionalArchetypeWeights{.primaryIdentifier = ArchetypeIdentifier::StratifiedFluvialIncision,
                                 .weights = {0.0f, 0.0f, 0.0f, 0.0f, 1.0f},
                                 .isFallback = false},
        buriedSedimentaryOutcrop);
    const ArchetypeGeometryContributions moltenGeometry = evaluateArchetypeGeometryContributions(
        RegionalArchetypeWeights{.primaryIdentifier = ArchetypeIdentifier::OrogenicFoldBelt,
                                 .weights = {0.0f, 0.0f, 0.0f, 1.0f},
                                 .isFallback = false},
        moltenOutcrop);

    RegionalArchetypeWeights blendedLandAndOcean{};
    blendedLandAndOcean.primaryIdentifier = ArchetypeIdentifier::HumusCanopyFloor;
    blendedLandAndOcean.isFallback = false;
    blendedLandAndOcean.weights = {0.0f, 0.0f, 0.50f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.50f, 0.0f};
    const ArchetypeGeometryContributions blendedGeometry = evaluateArchetypeGeometryContributions(blendedLandAndOcean);

    const bool compositeChecksPassed =
        !fallbackGeometry.hasAnyContribution() && !oceanGeometry.hasAnyContribution() &&
        forestGeometry.sdfContribution.enabled && !forestGeometry.meshletContribution.enabled &&
        forestGeometry.surfelContribution.enabled && forestGeometry.isHybridComposite() &&
        prismaticHybrid.isHybridComposite() && prismaticHybrid.sdfContribution.enabled &&
        prismaticHybrid.sdfContribution.carriesUnderlyingSubstrate &&
        prismaticHybrid.sdfContribution.delegatesSharpSurfaceToMeshlets &&
        prismaticHybrid.meshletContribution.enabled &&
        prismaticHybrid.meshletContribution.mechanismKind == ProceduralMeshletMechanismKind::PrismaticCoolingColumns &&
        prismaticHybrid.meshletContribution.weight >= 0.90f &&
        prismaticHybrid.meshletContribution.jointHalfWidthMeters >= 0.011f &&
        prismaticHybrid.meshletContribution.jointHalfWidthMeters <= 0.018f &&
        prismaticHybrid.meshletContribution.edgeBevelMeters >= 0.012f && prismaticHybrid.surfelContribution.enabled &&
        !buriedSedimentary.meshletContribution.enabled && buriedSedimentary.sdfContribution.enabled &&
        !buriedSedimentary.sdfContribution.delegatesSharpSurfaceToMeshlets &&
        !moltenGeometry.meshletContribution.enabled && blendedGeometry.sdfContribution.enabled &&
        std::abs(blendedGeometry.sdfContribution.weight - 0.50f) < 1.0e-4f &&
        blendedGeometry.surfelContribution.enabled &&
        std::abs(blendedGeometry.surfelContribution.weight - 0.50f) < 1.0e-4f;
    if (!compositeChecksPassed) {
        std::fprintf(stderr,
                     "[FAIL] PrismaticChecks: composite ArchetypeGeometryContributions contract failed "
                     "(prismaticSdf=%d prismaticMeshlet=%d prismaticSurfel=%d blendedSdf=%.3f blendedSurfel=%.3f)\n",
                     prismaticHybrid.sdfContribution.enabled ? 1 : 0,
                     prismaticHybrid.meshletContribution.enabled ? 1 : 0,
                     prismaticHybrid.surfelContribution.enabled ? 1 : 0, blendedGeometry.sdfContribution.weight,
                     blendedGeometry.surfelContribution.weight);
        return false;
    }

    return true;
}

} // namespace derivean::engine::test::detail
