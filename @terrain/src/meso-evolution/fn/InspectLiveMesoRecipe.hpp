#pragma once

#include "meso-evolution/schema/MesoEvolutionRecipe.hpp"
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

// Compares a compiled planetary tile recipe against the 12 canonical @catalog Meso presets to provide direct isolation
// keys for lookdev reproduction.
[[nodiscard]] MatchedCatalogMesoRecipe matchNearestCatalogMesoRecipe(const MesoEvolutionRecipe& recipe,
                                                                     bool hasSubaerialEvolution);

} // namespace derivean::terrain::meso_evolution
