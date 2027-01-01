#pragma once

#include "planet-surface/fn/EvaluateSurfaceWeatheringUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "procedural-pbr-cache/constant/BaselineSurfaceMatterRecipes.hpp"
#include "procedural-pbr-cache/constant/ProceduralPbrCacheConstants.hpp"
#include "procedural-pbr-cache/fn/QuantizeMaterialSurfaceRecipeKey.hpp"
#include "procedural-pbr-cache/schema/MaterialSurfaceRecipe.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <optional>

namespace derivean::render::proceduralPbrCache {

struct RegionalSurfaceModulationContext {
    float climaticMoisture = 0.0f;
    float climaticAridity = 0.0f;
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
        // Keep shared global terrain PBR tiles strictly dry so camera-local moisture never darkens distant terrain;
        // runtime wetness is evaluated strictly per pixel from authoritative surface wetness and water proximity.
        recipe.moistureFraction = 0.0f;
        recipe.patternSeed = (recipe.patternSeed ^ (region.regionalPatternSalt * 2654435761U)) | 1U;
        recipe = sanitizeMaterialSurfaceRecipe(recipe);
    }
    return recipes;
}

// Resolves a deterministic active working-set bitmask (<= proceduralPbrActiveWorkingSetLimit = 18 classes) from
// explicitly observed clipmap/specimen classes plus regional climate & geochemical priority order so the 22-slot
// <= 64 MB LRU cache always preserves >= 4 free progressive-streaming headroom slots with zero frame-to-frame
// thrashing.
[[nodiscard]] inline std::uint32_t resolveActiveProceduralPbrClassMask(
    const RegionalSurfaceModulationContext& region, std::uint32_t explicitPriorityMask,
    std::uint32_t maximumActiveClasses = proceduralPbrActiveWorkingSetLimit) noexcept {
    using namespace engine::surfaceExplorer;
    constexpr std::uint32_t validClassMask = (1U << proceduralPbrMatterClassCount) - 1U;
    const std::uint32_t cappedLimit = std::min(maximumActiveClasses, proceduralPbrSlotCapacity);
    std::uint32_t resolvedMask = 0U;
    std::uint32_t selectedCount = 0U;

    const auto tryInsertClass = [&](std::uint32_t matterClass) noexcept {
        if (matterClass >= proceduralPbrMatterClassCount || selectedCount >= cappedLimit) {
            return;
        }
        const std::uint32_t bit = 1U << matterClass;
        if ((resolvedMask & bit) == 0U) {
            resolvedMask |= bit;
            ++selectedCount;
        }
    };

    const std::uint32_t sanitizedExplicit = explicitPriorityMask & validClassMask;
    for (std::uint32_t matterClass = 0U; matterClass < proceduralPbrMatterClassCount; ++matterClass) {
        if ((sanitizedExplicit & (1U << matterClass)) != 0U) {
            tryInsertClass(matterClass);
        }
    }

    // Core baseline planetary classes + climate-relevant regional breakup and 3D volumetric vein/seam classes.
    const std::array<std::uint32_t, 12U> corePriorityOrder{{
        surfaceMatterClassIgneousGranite,
        surfaceMatterClassSandstoneSedimentary,
        surfaceMatterClassMaficCrystalline,
        surfaceMatterClassCarbonateLimestone,
        surfaceMatterClassShaleFine,
        surfaceMatterClassTalusScree,
        surfaceMatterClassSoilClayLoam,
        surfaceMatterClassSandAeolian,
        surfaceMatterClassOrganicTurfMoss,
        surfaceMatterClassSnowFirn,
        surfaceMatterClassGlacialBlueIce,
        surfaceMatterClassCrystallineQuartzVein,
    }};
    for (const std::uint32_t matterClass : corePriorityOrder) {
        tryInsertClass(matterClass);
    }

    if (region.climaticAridity >= region.climaticMoisture + 0.15f) {
        const std::array<std::uint32_t, 8U> aridPriorityOrder{{
            surfaceMatterClassEvaporiteSalt,
            surfaceMatterClassFerruginousLaterite,
            surfaceMatterClassDesiccatedClayCrust,
            surfaceMatterClassIronOxideHematite,
            surfaceMatterClassCarbonaceousCoalSeam,
            surfaceMatterClassNativeMetalQuartzVein,
            surfaceMatterClassVolcanicTuffScoria,
            surfaceMatterClassMetamorphicGneiss,
        }};
        for (const std::uint32_t matterClass : aridPriorityOrder) {
            tryInsertClass(matterClass);
        }
    } else if (region.climaticMoisture >= region.climaticAridity + 0.15f) {
        const std::array<std::uint32_t, 8U> humidPriorityOrder{{
            surfaceMatterClassRiverCobbleGravel,
            surfaceMatterClassPeatHumus,
            surfaceMatterClassChalkTravertine,
            surfaceMatterClassMetamorphicGneiss,
            surfaceMatterClassDarkSlate,
            surfaceMatterClassIronOxideHematite,
            surfaceMatterClassNativeMetalQuartzVein,
            surfaceMatterClassCopperSulfideOre,
        }};
        for (const std::uint32_t matterClass : humidPriorityOrder) {
            tryInsertClass(matterClass);
        }
    } else {
        const std::array<std::uint32_t, 10U> balancedPriorityOrder{{
            surfaceMatterClassMetamorphicGneiss,
            surfaceMatterClassRiverCobbleGravel,
            surfaceMatterClassIronOxideHematite,
            surfaceMatterClassNativeMetalQuartzVein,
            surfaceMatterClassCarbonaceousCoalSeam,
            surfaceMatterClassCopperSulfideOre,
            surfaceMatterClassChalkTravertine,
            surfaceMatterClassEvaporiteSalt,
            surfaceMatterClassMoltenSilicateCrust,
            surfaceMatterClassVolcanicTuffScoria,
        }};
        for (const std::uint32_t matterClass : balancedPriorityOrder) {
            tryInsertClass(matterClass);
        }
    }

    for (std::uint32_t matterClass = 0U; matterClass < proceduralPbrMatterClassCount && selectedCount < cappedLimit;
         ++matterClass) {
        tryInsertClass(matterClass);
    }
    return resolvedMask;
}

} // namespace derivean::render::proceduralPbrCache
