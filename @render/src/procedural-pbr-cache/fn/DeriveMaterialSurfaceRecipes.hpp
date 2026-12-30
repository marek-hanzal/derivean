#pragma once

#include "planet-surface/fn/EvaluateSurfaceWeatheringUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "procedural-pbr-cache/constant/BaselineSurfaceMatterRecipes.hpp"
#include "procedural-pbr-cache/constant/ProceduralPbrCacheConstants.hpp"
#include "procedural-pbr-cache/fn/QuantizeMaterialSurfaceRecipeKey.hpp"
#include "procedural-pbr-cache/schema/MaterialSurfaceRecipe.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <optional>

namespace derivean::render::proceduralPbrCache {

struct RegionalSurfaceModulationContext {
    float climaticMoisture = 0.0f;
    float climaticAridity = 0.0f;
    float regionalWetness = 0.0f;
    float brittleDamage = 0.25f;
    float lithificationFraction = 0.85f;
    float organicBiomassFactor = 0.0f;
    std::uint32_t regionalPatternSalt = 0U;
};

[[nodiscard]] inline RegionalSurfaceModulationContext sampleRegionalSurfaceModulationContext(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief,
    const world::PlanetSurfaceUniforms& surfaceUniforms) noexcept {
    RegionalSurfaceModulationContext context{};
    context.climaticMoisture = std::clamp(surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.x, 0.0f, 1.0f);
    context.climaticAridity = std::clamp(surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.y, 0.0f, 1.0f);
    const std::optional<engine::terrainArchetypes::WorldArchetypeContext> archetypeContextOptional =
        world::sampleObserverWorldArchetypeContext(explorer, planetRadiusMeters, relief);
    if (!archetypeContextOptional.has_value()) {
        return context;
    }
    const engine::terrainArchetypes::WorldArchetypeContext& archetypeContext = *archetypeContextOptional;

    const float rainWetness =
        std::clamp(static_cast<float>(archetypeContext.livePrecipitationRateMetersPerSecond * 1.5e5), 0.0f, 1.0f);
    context.regionalWetness = std::clamp(
        std::max(static_cast<float>(archetypeContext.poreMoistureFraction) * 0.55f, rainWetness), 0.0f, 1.0f);
    context.brittleDamage = std::clamp(static_cast<float>(archetypeContext.brittleDamage), 0.0f, 1.0f);
    context.lithificationFraction =
        std::clamp(static_cast<float>(archetypeContext.sedimentLithificationFraction), 0.0f, 1.0f);
    context.organicBiomassFactor =
        std::clamp(static_cast<float>(archetypeContext.vegetationCarbonKilogramsPerSquareMeter * 0.25), 0.0f, 1.0f);
    context.regionalPatternSalt =
        static_cast<std::uint32_t>((archetypeContext.planetSeed ^ (archetypeContext.planetSeed >> 32U)) & 0xFFFFU);
    return context;
}

[[nodiscard]] inline std::array<MaterialSurfaceRecipe, proceduralPbrMatterClassCount>
deriveRegionalMaterialSurfaceRecipes(const RegionalSurfaceModulationContext& region) noexcept {
    std::array<MaterialSurfaceRecipe, proceduralPbrMatterClassCount> recipes = baselineSurfaceMatterRecipes;
    const float weatheringShift = 0.18f * region.climaticMoisture - 0.10f * region.climaticAridity;
    const float fractureBoost = 0.18f * (region.brittleDamage - 0.25f);
    const float porosityBoost = 0.12f * (1.0f - region.lithificationFraction);
    for (std::uint32_t rowIndex = 0U; rowIndex < proceduralPbrMatterClassCount; ++rowIndex) {
        MaterialSurfaceRecipe& recipe = recipes[rowIndex];
        recipe.weatheringAge = std::clamp(recipe.weatheringAge + weatheringShift, 0.05f, 0.95f);
        if (recipe.fractureDensity > 0.05f) {
            recipe.fractureDensity = std::clamp(recipe.fractureDensity + fractureBoost, 0.05f, 0.98f);
        }
        recipe.porosity =
            std::clamp(recipe.porosity + porosityBoost * (1.0f - recipe.crystalSparkleStrength), 0.02f, 0.95f);
        recipe.organicLitterFraction =
            std::clamp(recipe.organicLitterFraction + 0.12f * region.organicBiomassFactor * recipe.porosity *
                                                          (1.0f - recipe.crystalSparkleStrength),
                       0.0f, 0.98f);
        recipe.moistureFraction =
            std::clamp(region.regionalWetness * (1.0f - recipe.crystalSparkleStrength), 0.0f, 1.0f);
        recipe.patternSeed = (recipe.patternSeed ^ (region.regionalPatternSalt * 2654435761U)) | 1U;
        recipe = sanitizeMaterialSurfaceRecipe(recipe);
    }
    return recipes;
}

} // namespace derivean::render::proceduralPbrCache
