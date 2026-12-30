#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalDomainWarp3D.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

inline constexpr std::size_t volumetricBrickColumnSlotCount =
    static_cast<std::size_t>(volumetricBrickSampledCornersPerSide) *
    static_cast<std::size_t>(volumetricBrickSampledCornersPerSide);

// Brick-wide reusable VolumeStack cache storing deduplicated PreparedGeologicalRecipeConstants (O(1) slot lookup,
// zero thrashing across continuously blended archetype transitions), per-column invariants, and brick-wide 3D lattice
// caches shared across corners, 4-tap edge normals, and surface vertices.
struct VolumetricBrickGeologicalStackCache {
    struct CachedRecipeEntry {
        terrainArchetypes::GeologicalStackRecipe recipe{};
        double filterWidthMeters = -1.0;
        terrainArchetypes::ArchetypeLodContext lodContext{};
        terrainArchetypes::detail::PreparedGeologicalRecipeConstants constants{};
    };

    std::vector<CachedRecipeEntry> uniqueRecipes{};
    std::array<std::uint16_t, volumetricBrickColumnSlotCount> columnRecipeIndices{};
    std::array<terrainArchetypes::detail::PreparedColumnVolumeStackInvariants, volumetricBrickColumnSlotCount>
        columnInvariants{};
    std::array<std::uint8_t, volumetricBrickColumnSlotCount> columnInvariantsValid{};
    terrainArchetypes::detail::GeologicalDomainWarpLatticeCache latticeCache{};

    void resetForBrick() noexcept {
        uniqueRecipes.clear();
        columnRecipeIndices.fill(std::numeric_limits<std::uint16_t>::max());
        columnInvariantsValid.fill(0U);
        latticeCache = {};
    }

    [[nodiscard]] std::uint16_t internRecipeConstants(const terrainArchetypes::GeologicalStackRecipe& recipe,
                                                      double horizontalFilterWidthMeters) {
        const double safeFilter = std::max(horizontalFilterWidthMeters, 0.25);
        const std::size_t searchStart = uniqueRecipes.size() > 4U ? (uniqueRecipes.size() - 4U) : 0U;
        for (std::size_t index = uniqueRecipes.size(); index > searchStart; --index) {
            const CachedRecipeEntry& entry = uniqueRecipes[index - 1U];
            if (entry.filterWidthMeters == safeFilter && entry.recipe == recipe) {
                return static_cast<std::uint16_t>(index - 1U);
            }
        }
        const std::uint32_t level = safeFilter <= 0.5 ? 0U : (safeFilter <= 1.0 ? 1U : (safeFilter <= 2.0 ? 2U : 3U));
        const terrainArchetypes::ArchetypeLodContext lodContext{level, safeFilter * 64.0, 0.0, safeFilter, 0.05};
        uniqueRecipes.push_back(CachedRecipeEntry{
            .recipe = recipe,
            .filterWidthMeters = safeFilter,
            .lodContext = lodContext,
            .constants = terrainArchetypes::detail::prepareGeologicalRecipeConstants(recipe, lodContext),
        });
        return static_cast<std::uint16_t>(uniqueRecipes.size() - 1U);
    }

    [[nodiscard]] const CachedRecipeEntry& acquireRecipeEntry(const terrainArchetypes::GeologicalStackRecipe& recipe,
                                                              double horizontalFilterWidthMeters) {
        const std::uint16_t slotIndex = internRecipeConstants(recipe, horizontalFilterWidthMeters);
        return uniqueRecipes[slotIndex];
    }

    [[nodiscard]] const CachedRecipeEntry* findColumnRecipeEntry(std::size_t columnSlot) const noexcept {
        if (columnSlot >= volumetricBrickColumnSlotCount) {
            return nullptr;
        }
        const std::uint16_t recipeIndex = columnRecipeIndices[columnSlot];
        return recipeIndex < uniqueRecipes.size() ? &uniqueRecipes[recipeIndex] : nullptr;
    }
};

[[nodiscard]] inline terrainArchetypes::ArchetypeLodContext makeVolumetricGeologicalLodContext(
    double horizontalFilterWidthMeters) noexcept {
    const double safeFilter = std::max(horizontalFilterWidthMeters, 0.25);
    const std::uint32_t level = safeFilter <= 0.5 ? 0U : (safeFilter <= 1.0 ? 1U : (safeFilter <= 2.0 ? 2U : 3U));
    return {level, safeFilter * 64.0, 0.0, safeFilter, 0.05};
}

struct GeologicalStackVerticalExtent {
    double undercutMeters = 0.5;
    double overhangMeters = 0.5;
};

[[nodiscard]] inline GeologicalStackVerticalExtent computeGeologicalVolumeStackVerticalExtentMeters(
    const terrainArchetypes::GeologicalStackRecipe& recipe, double horizontalFilterWidthMeters, double cosineSlope,
    double solidBedElevationMeters, double baseMacroElevationMeters) noexcept {
    const auto& sanitize = terrainArchetypes::detail::sanitizeNonNegativeDouble;
    const double threeDimensionalGate =
        terrainArchetypes::detail::evaluateThreeDimensionalFilterGate(horizontalFilterWidthMeters);
    const double softRecess = sanitize(recipe.softLayerRecessDepthMeters);
    const double precipitateLip = sanitize(recipe.precipitateTerraceLipOverhangMeters);
    const double mantleThickness =
        sanitize(recipe.talusDepositThicknessMeters) + sanitize(recipe.soilMantleCapThicknessMeters) +
        sanitize(recipe.soilMantleLipOverhangMeters) + sanitize(recipe.snowAccumulationThicknessMeters) +
        sanitize(recipe.cryosphereIceMantleThicknessMeters);
    const double envelopeCeilingMeters = std::max(sanitize(recipe.overhangEnvelopeVerticalMeters), 4.0);
    const double heightAboveArchSillMeters =
        solidBedElevationMeters - (baseMacroElevationMeters + sanitize(recipe.basalArchFloorClearanceMeters));
    const double archUndercutExtentMeters =
        (sanitize(recipe.basalArchApertureHeightMeters) > 0.5 && heightAboveArchSillMeters > 10.0)
            ? std::clamp(heightAboveArchSillMeters + 2.0, 0.0, 80.0) * threeDimensionalGate
            : 0.0;
    const double inverseCosineSlope = 1.0 / std::max(cosineSlope, 0.25);
    const double undercutSignedDistanceMeters = (1.68 * softRecess + precipitateLip + 1.0) * threeDimensionalGate;
    const double overhangSignedDistanceMeters =
        (1.25 * sanitize(recipe.hardLedgeProtrusionMeters) + precipitateLip) * threeDimensionalGate + mantleThickness;
    return {0.50 + std::max(std::min(undercutSignedDistanceMeters * inverseCosineSlope, envelopeCeilingMeters + 4.0),
                            archUndercutExtentMeters),
            0.50 + std::min(overhangSignedDistanceMeters * inverseCosineSlope, envelopeCeilingMeters + 6.0)};
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
