#pragma once

#include "meso-evolution/schema/MesoEvolutionRecipe.hpp"
#include "meso-evolution/schema/PlanetaryOperatorWeightsSample.hpp"
#include "surface-inspection/schema/MesoOperatorInspection.hpp"

#include <string>
#include <vector>

namespace derivean::terrain::meso_evolution {

struct MatchedCatalogMesoRecipe {
    std::string recipeLabel;
    std::string nearestCatalogRecipeName;
    std::string catalogSpecimenIdentifier;
    double similarity = 0.0;
};

// Extracts all active (weight > 0) GPU Meso evolution operators from a compiled tile recipe with exact strengths,
// iteration budgets, and compact numeric parameter summaries.
[[nodiscard]] std::vector<engine::surfaceInspection::MesoOperatorInspection> summarizeActiveMesoOperators(
    const MesoEvolutionRecipe& recipe);

// Extracts TRUE local per-cell active GPU Meso evolution operators at a specific inspected world point using the
// bilinearly sampled 12-channel operator-space weight maps (zero misleading tile-mean operator listings).
[[nodiscard]] std::vector<engine::surfaceInspection::MesoOperatorInspection> summarizeActiveMesoOperatorsAtPoint(
    const MesoEvolutionRecipe& recipe, const PlanetaryOperatorWeightsSample& localWeights);

// Compares a compiled planetary tile recipe against the 12 canonical @catalog Meso presets to provide direct isolation
// keys for lookdev reproduction.
[[nodiscard]] MatchedCatalogMesoRecipe matchNearestCatalogMesoRecipe(const MesoEvolutionRecipe& recipe,
                                                                     bool hasSubaerialEvolution);

// Matches the nearest @catalog Meso preset from TRUE local per-cell active operator weights at an inspected point.
[[nodiscard]] MatchedCatalogMesoRecipe matchNearestCatalogMesoRecipeAtPoint(
    const MesoEvolutionRecipe& recipe, const PlanetaryOperatorWeightsSample& localWeights, bool hasSubaerialEvolution);

} // namespace derivean::terrain::meso_evolution
