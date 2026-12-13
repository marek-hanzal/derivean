#pragma once

#include "chemistry/schema/ElementMasses.hpp"
#include "magma/constant/RetainedSilicate.hpp"
#include "world-material/fn/Inventory.hpp"

#include <algorithm>
#include <numeric>
#include <span>

namespace derivean::simulation::magma {

[[nodiscard]] inline std::vector<world::MaterialDefinition> materialCatalog() {
    return {{retainedSilicateIdentity(), "homogeneous"}};
}

[[nodiscard]] inline world::MaterialComposition silicateRecipe(const chemistry::ElementMasses& elements) {
    const double mass = std::accumulate(elements.begin(), elements.end(), 0.);
    world::MaterialComposition composition;
    for (std::size_t index = 0; index < elements.size(); ++index) {
        composition.massFractions.emplace_back(chemistry::elementNames[index], elements[index] / mass);
    }
    return composition;
}

[[nodiscard]] inline std::optional<world::MaterialInventory> silicateInventory(
    std::shared_ptr<const world::WorldGrid> grid, const chemistry::ElementMasses& elements,
    std::span<const chemistry::ElementMasses> surface = {}) {
    std::vector<world::MaterialComposition> recipes;
    recipes.reserve(surface.size() + 1);
    recipes.push_back(silicateRecipe(elements));
    for (const auto& local : surface) {
        recipes.push_back(silicateRecipe(local));
    }
    return world::makeInventory(std::move(grid), materialCatalog(), std::move(recipes), {"post-impact assembly"});
}

// Resolve names once per recipe. The current silicate law only supports this chemical basis.
[[nodiscard]] inline std::optional<chemistry::ElementMasses> silicateFractions(
    const world::MaterialComposition& composition) {
    chemistry::ElementMasses fractions{};
    std::size_t next = 0;
    for (const auto& [name, fraction] : composition.massFractions) {
        if (next < fractions.size() && name == chemistry::elementNames[next]) {
            fractions[next++] = fraction;
            continue;
        }
        next = fractions.size();
        const auto iterator = std::ranges::find(chemistry::elementNames, name);
        if (iterator == chemistry::elementNames.end()) {
            return {};
        }
        fractions[iterator - chemistry::elementNames.begin()] = fraction;
    }
    return fractions;
}

} // namespace derivean::simulation::magma
