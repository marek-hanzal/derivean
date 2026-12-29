#pragma once

#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Evaluates authoritative macro terrain archetype elevation (alpine ranges, incised canyons, glacial troughs,
// jointed pillar fields, travertine cascades, and woodland ridges) into the toroidal surface lighting clipmap so
// distant horizon self-shadowing (> 4.8 km) and world-space terrain AO/GI match CDLOD macro relief cleanly.
inline void applyClipmapArchetypeElevationIfApplicable(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, glm::dvec3 surfaceDirectionUnit,
    double planetRadiusMeters, double filterWidthMeters,
    const engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& oceanSurfaceDecomposition,
    std::uint32_t& hintTriangleIndexInOut,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters,
    const engine::surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion,
    double& elevationMetersInOut) noexcept {
    if (!planetary.processFields.valid || oceanSurfaceDecomposition.hasWater) {
        return;
    }
    using namespace engine::terrainArchetypes;
    const core::Vector3Double unitDirection{surfaceDirectionUnit.x, surfaceDirectionUnit.y, surfaceDirectionUnit.z};
    const WorldArchetypeContext worldContext = sampleWorldArchetypeContextFromPlanetaryReliefDirect(
        planetary, unitDirection, planetRadiusMeters, hintTriangleIndexInOut, singleTriangleRegion,
        regionalImpactCraters, nullptr, LiveArchetypeEvents{});
    if (worldContext.hasWater) {
        return;
    }
    constexpr ArchetypeDebugSettings solidDebugSettings{.enableMicroLayer = false, .enableInstanceChannel = false};
    const RegionalArchetypeWeights weights = evaluateRegionalArchetype(worldContext, solidDebugSettings);
    const ArchetypeIdentifier primary = weights.primaryIdentifier;
    if (weights.isFallback || primary == ArchetypeIdentifier::Fallback ||
        primary == ArchetypeIdentifier::LiquidWaterOcean) {
        return;
    }
    if (primary == ArchetypeIdentifier::MoltenSilicateOcean && filterWidthMeters >= 6.0) {
        return;
    }
    const ArchetypeLandCornerElevationSample sculptedSample = evaluateArchetypeLandCornerElevationSample(
        worldContext.unitDirection, worldContext, weights, 1.0, filterWidthMeters);
    if (sculptedSample.valid && std::isfinite(sculptedSample.solidBedElevationMeters)) {
        elevationMetersInOut = sculptedSample.solidBedElevationMeters;
    }
}

} // namespace derivean::render::world
