#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceVolumetricTerrain {

[[nodiscard]] inline terrainArchetypes::OwnedGeologicalColumnStack prepareVolumetricGeologicalColumnStack(
    const VolumetricTerrainColumnContext& column,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr) noexcept {
    terrainArchetypes::OwnedGeologicalColumnStack preparedStack =
        terrainArchetypes::prepareGeologicalColumnStack(column.archetypeWorldContext, stratigraphyState);
    terrainArchetypes::detail::applyGeologicalColumnMacroCoupling(column.geologicalColumnMacroCoupling,
                                                                  preparedStack.columnStack);
    return preparedStack;
}

namespace detail {

struct HorizonProfileDeduplicationKey {
    bool usesAuthoritativeStratigraphy = false;
    std::uint32_t columnIndex = 0U;
    double evaporiteThicknessMeters = 0.0;
    double carbonateThicknessMeters = 0.0;
    double coarseSiliciclasticThicknessMeters = 0.0;
    double fineSiliciclasticThicknessMeters = 0.0;
    double sedimentLithificationFraction = 0.0;
    double brittleDamage = 0.0;
    double budykoAridityIndex = 0.0;
    double basaltFraction = 0.0;
    double felsicFraction = 0.0;
    double carbonateFraction = 0.0;
    double crustalTotalThicknessMeters = 0.0;
    double extrusiveEdificeThicknessMeters = 0.0;

    [[nodiscard]] bool operator==(const HorizonProfileDeduplicationKey&) const noexcept = default;
};

[[nodiscard]] inline HorizonProfileDeduplicationKey buildHorizonProfileDeduplicationKey(
    const terrainArchetypes::WorldArchetypeContext& worldContext,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState) noexcept {
    const std::size_t index = static_cast<std::size_t>(worldContext.columnIndex);
    const bool usesAuthoritativeStratigraphy =
        stratigraphyState != nullptr && index < stratigraphyState->activeUnitCount.size() &&
        !stratigraphyState->layers.empty() && stratigraphyState->activeUnitCount[index] >= 3U;
    if (usesAuthoritativeStratigraphy) {
        return HorizonProfileDeduplicationKey{
            .usesAuthoritativeStratigraphy = true,
            .columnIndex = worldContext.columnIndex,
        };
    }
    return HorizonProfileDeduplicationKey{
        .usesAuthoritativeStratigraphy = false,
        .evaporiteThicknessMeters = worldContext.evaporiteThicknessMeters,
        .carbonateThicknessMeters = worldContext.carbonateThicknessMeters,
        .coarseSiliciclasticThicknessMeters = worldContext.coarseSiliciclasticThicknessMeters,
        .fineSiliciclasticThicknessMeters = worldContext.fineSiliciclasticThicknessMeters,
        .sedimentLithificationFraction = worldContext.sedimentLithificationFraction,
        .brittleDamage = worldContext.brittleDamage,
        .budykoAridityIndex = worldContext.budykoAridityIndex,
        .basaltFraction = worldContext.basaltFraction,
        .felsicFraction = worldContext.felsicFraction,
        .carbonateFraction = worldContext.carbonateFraction,
        .crustalTotalThicknessMeters = worldContext.crustalTotalThicknessMeters,
        .extrusiveEdificeThicknessMeters = worldContext.extrusiveEdificeThicknessMeters,
    };
}

} // namespace detail

// Precomputes deduplicated SharedColumnHorizonProfile entries and compact per-corner PreparedGeologicalColumnStack
// headers across a 19x19 VolumetricTerrainColumnGrid (16x smaller memory footprint per brick).
inline void prepareVolumetricColumnGridGeologicalStacks(
    VolumetricTerrainColumnGrid& columnGridInOut,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr) {
    columnGridInOut.hasActiveGeologicalVolumeStack = false;
    columnGridInOut.stratigraphyState = stratigraphyState;
    columnGridInOut.uniqueHorizonProfiles.clear();
    columnGridInOut.cornerHorizonProfileIndices.clear();
    columnGridInOut.cornerGeologicalColumnStacks.clear();
    if (!columnGridInOut.valid || columnGridInOut.cornerColumns.empty()) {
        return;
    }
    const bool anyActiveCorner = std::any_of(
        columnGridInOut.cornerColumns.begin(), columnGridInOut.cornerColumns.end(), [](const auto& corner) noexcept {
            return corner.hasGeologicalStackRecipe && corner.geologicalStackRecipeWeight > 1.0e-5f &&
                   !corner.overriddenByLiveSurfaceEdit && !corner.hasAuthoritativeMoltenSurface;
        });
    if (!anyActiveCorner) {
        return;
    }
    columnGridInOut.hasActiveGeologicalVolumeStack = true;
    const std::size_t cornerTotal = columnGridInOut.cornerColumns.size();
    columnGridInOut.uniqueHorizonProfiles.reserve(8U);
    columnGridInOut.cornerHorizonProfileIndices.assign(cornerTotal, std::numeric_limits<std::uint16_t>::max());
    columnGridInOut.cornerGeologicalColumnStacks.resize(cornerTotal);

    std::vector<detail::HorizonProfileDeduplicationKey> uniqueKeys;
    uniqueKeys.reserve(8U);
    for (std::size_t slot = 0U; slot < cornerTotal; ++slot) {
        const VolumetricTerrainColumnContext& corner = columnGridInOut.cornerColumns[slot];
        if (!corner.hasGeologicalStackRecipe || !(corner.geologicalStackRecipeWeight > 1.0e-5f)) {
            continue;
        }
        const detail::HorizonProfileDeduplicationKey key =
            detail::buildHorizonProfileDeduplicationKey(corner.archetypeWorldContext, stratigraphyState);
        std::uint16_t profileIndex = std::numeric_limits<std::uint16_t>::max();
        const std::size_t searchStart = uniqueKeys.size() > 8U ? (uniqueKeys.size() - 8U) : 0U;
        for (std::size_t candidate = uniqueKeys.size(); candidate > searchStart; --candidate) {
            if (uniqueKeys[candidate - 1U] == key) {
                profileIndex = static_cast<std::uint16_t>(candidate - 1U);
                break;
            }
        }
        if (profileIndex == std::numeric_limits<std::uint16_t>::max()) {
            profileIndex = static_cast<std::uint16_t>(columnGridInOut.uniqueHorizonProfiles.size());
            uniqueKeys.push_back(key);
            columnGridInOut.uniqueHorizonProfiles.push_back(
                terrainArchetypes::prepareColumnHorizonProfile(corner.archetypeWorldContext, stratigraphyState));
        }
        columnGridInOut.cornerHorizonProfileIndices[slot] = profileIndex;
        terrainArchetypes::PreparedGeologicalColumnStack preparedStack =
            terrainArchetypes::prepareGeologicalColumnStackWithHorizons(corner.archetypeWorldContext, nullptr);
        terrainArchetypes::detail::applyGeologicalColumnMacroCoupling(corner.geologicalColumnMacroCoupling,
                                                                      preparedStack);
        columnGridInOut.cornerGeologicalColumnStacks[slot] = preparedStack;
    }
    for (std::size_t slot = 0U; slot < cornerTotal; ++slot) {
        const std::uint16_t profileIndex = columnGridInOut.cornerHorizonProfileIndices[slot];
        if (profileIndex < columnGridInOut.uniqueHorizonProfiles.size()) {
            columnGridInOut.cornerGeologicalColumnStacks[slot].horizonProfile =
                &columnGridInOut.uniqueHorizonProfiles[profileIndex];
        }
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain
