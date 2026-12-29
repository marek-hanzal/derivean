#pragma once

#include "stratified-continuum/schema/StratifiedTileOverlapSet.hpp"
#include "surface-relief/fn/InternalSedimentaryStratigraphyProfile.hpp"
#include "surface-relief/schema/SurfaceMaterialLayerStack.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/GeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <memory>

namespace derivean::engine::surfaceVolumetricTerrain {

// Column-hoisted 2D authoritative macro planetary state evaluated once per horizontal (east, south) column and reused
// across every vertical elevation sample in the 3D volumetric brick evaluator.
struct VolumetricTerrainColumnContext {
    glm::dvec2 chartPositionMeters{0.0, 0.0};
    glm::dvec3 surfaceDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 chartEastUnit{1.0, 0.0, 0.0};
    glm::dvec3 chartSouthUnit{0.0, 0.0, 1.0};
    glm::dvec3 planetFixedSurfaceMeters{0.0, 0.0, 0.0};
    double solidBedElevationMeters = 0.0;
    double macroGradientEast = 0.0;
    double macroGradientSouth = 0.0;
    double macroSlopeMagnitude = 0.0;
    float surfaceTemperatureKelvin = 288.0f;
    glm::vec3 matteAlbedoRgb{0.18f, 0.16f, 0.14f};
    glm::vec3 dryBedAlbedoRgb{0.18f, 0.16f, 0.14f};
    surfaceExplorer::SurfaceMaterialLayerStack layerStack{};
    surfaceExplorer::SurfaceOpticalProperties opticalProperties{};
    surfaceExplorer::SurfaceProcessPointSample processPoint{};
    surfaceExplorer::detail::stratigraphy::SedimentaryStratigraphyContext stratigraphyContext{};
    bool hasAuthoritativeMoltenSurface = false;
    bool overriddenByLiveSurfaceEdit = false;
    bool hasWater = false;
    bool consolidatedSeaIce = false;
    bool planetaryConsolidatedSeaIce = false;
    float seaIceBlendWeight = 0.0f;
    double stillWaterReferenceElevationMeters = -1.0e6;
    double waterSurfaceElevationMeters = -1.0e6;
    double waterDepthMeters = 0.0;
    float seabedWetnessFraction = 0.0f;
    double soilThicknessMeters = 0.0;
    double snowBlanketThicknessMeters = 0.0;
    double glacialBlueIceThicknessMeters = 0.0;
    double beddingDipRadians = 0.0;
    double beddingDipOffsetMeters = 0.0;
    double brittleDamage = 0.0;
    double rockResistanceScale = 0.5;
    double tectonicFoldWarpMeters = 0.0;
    double sculptingLevelOfDetailWeight = 1.0;
    double voxelFilterWidthMeters = 0.25;
    double moltenSuppressionWeight = 1.0;
    float regionalSedimentaryBedResistance = 0.5f;
    float regionalCanyonWallExposure = 0.0f;
    float regionalExposedBedrockBoost = 0.0f;
    float regionalFaultFractureWeight = 0.0f;
    float regionalValleyChannelWeight = 0.0f;
    float regionalSedimentAlluviumDepthMeters = 0.0f;
    float regionalTalusDepthMeters = 0.0f;
    bool usedRegionalLandscapeSolver = false;
    bool hasAuthoritativeMesoscaleStratigraphy = false;
    stratifiedContinuum::StratifiedTileOverlapSet stratifiedContinuumTiles{};
    std::uint64_t planetSeed = 0U;
    terrainArchetypes::ArchetypeIdentifier primaryArchetype = terrainArchetypes::ArchetypeIdentifier::Fallback;
    bool isArchetypeFallbackGrey = true;
    terrainArchetypes::WorldArchetypeContext archetypeWorldContext{};
    terrainArchetypes::RegionalArchetypeWeights archetypeRegionalWeights{};
    glm::vec3 archetypeLinearAlbedoRgb = terrainArchetypes::fallbackLinearAlbedoRgb;
    float archetypeRoughness = terrainArchetypes::fallbackSurfaceRoughness;
    float archetypeTemperatureKelvin = 288.15f;
    float archetypeMoltenCrustWeight = 0.0f;
    float archetypeWetnessFraction = 0.0f;
    float archetypeSnowIceCoverFraction = 0.0f;
    std::uint8_t archetypePrimaryMatterClass = 0U;
    std::uint8_t archetypeSecondaryMatterClass = 0U;
    float archetypeSecondaryMatterBlend = 0.0f;
    float archetypeStratigraphicBandPhase = 0.5f;
    float archetypeThreeDimensionalDetailAmplitudeMeters = 0.0f;
    bool hasGeologicalStackRecipe = false;
    float geologicalStackRecipeWeight = 0.0f;
    terrainArchetypes::GeologicalStackRecipe geologicalStackRecipe{};
    terrainArchetypes::GeologicalColumnMacroCoupling geologicalColumnMacroCoupling{};
};

} // namespace derivean::engine::surfaceVolumetricTerrain
