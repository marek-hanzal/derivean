#pragma once

#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::surfaceVolumetricTerrain {

// Checks whether the 3D Geological VolumeStack owns the terrain column at surfaceDirectionUnit so legacy v4/v5
// StratifiedContinuum regional tiles are not auto-compiled over active VolumeStack terrain.
[[nodiscard]] inline bool isGeologicalVolumeStackActiveAtDirection(const surfaceExplorer::SurfaceRelief* relief,
                                                                   glm::dvec3 surfaceDirectionUnit,
                                                                   double radiusMeters) noexcept {
    if (relief == nullptr || !relief->planetaryCells ||
        !surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        return false;
    }
    const auto& planetary = *relief->planetaryCells;
    std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
    const terrainArchetypes::WorldArchetypeContext worldContext =
        terrainArchetypes::sampleWorldArchetypeContextFromPlanetaryReliefDirect(
            planetary, {surfaceDirectionUnit.x, surfaceDirectionUnit.y, surfaceDirectionUnit.z}, radiusMeters,
            triangleHint, nullptr, nullptr, relief);
    if (worldContext.hasWater) {
        return false;
    }
    constexpr terrainArchetypes::ArchetypeDebugSettings volumeOnlyDebugSettings{
        .enableMicroLayer = false,
        .enableInstanceChannel = false,
    };
    const terrainArchetypes::RegionalArchetypeWeights regionalWeights =
        terrainArchetypes::evaluateRegionalArchetype(worldContext, volumeOnlyDebugSettings, false);
    const terrainArchetypes::ResolvedGeologicalStackRecipe resolved =
        terrainArchetypes::resolveArchetypeGeologicalStackRecipe(regionalWeights.primaryIdentifier, worldContext,
                                                                 regionalWeights);
    return resolved.active && resolved.activeWeight > 1.0e-5f;
}

} // namespace derivean::engine::surfaceVolumetricTerrain
