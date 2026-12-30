#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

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
        maficRecipe.recipe.facetedPolyhedralBlockWeight < 0.70 || maficRecipe.recipe.embeddedMegablockWeight < 0.70 ||
        buriedRecipe.recipe.columnarCoolingJointWeight > 1.0e-6 ||
        moltenCoolingCheck.recipe.columnarCoolingJointWeight > 1.0e-6) {
        std::fprintf(stderr,
                     "[FAIL] PrismaticChecks: Pass 4b data-driven modulation failed "
                     "(mafic=%.2f radius=%.2f buried=%.2f molten=%.2f)\n",
                     maficRecipe.recipe.columnarCoolingJointWeight, maficRecipe.recipe.columnarCoolingCellRadiusMeters,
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
    return true;
}

} // namespace derivean::engine::test::detail
