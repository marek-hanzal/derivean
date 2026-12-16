#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"
#include "thermal-globe/schema/PackedGlobeVoronoiTopology.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <memory>
#include <vector>

namespace derivean::render::world {

struct PlanetSurfaceMap {
    std::shared_ptr<const derivean::world::voronoiSphere::VoronoiSphereGrid> grid;
    // Pre-packed GPU Voronoi topology + BVH cached per VoronoiSphereGrid on the background map worker.
    std::shared_ptr<const PackedGlobeVoronoiTopology> packedTopology;
    std::uint64_t visualRevision = 0U;
    double meanSurfaceRadiusMeters = 6.371e6;
    double meanSurfaceTemperatureKelvin = 1350.0;
    double surfaceAtmosphericPressureScale = 0.0;
    double atmosphericScaleHeightMeters = 8400.0;

    // Natural surface per-column visual data: xyz = matte linear diffuse albedoRGB, w = temperatureKelvin.
    std::vector<glm::vec4> naturalAlbedoAndTemperature;
    // Authoritative topographic relief per column: xyz = tangent elevation gradient, w = surfaceElevationMeters.
    std::vector<glm::vec4> surfaceReliefGradientsAndElevations;
    // Equal-solid-angle (longitude x sin(latitude)) coarse area-averaged (albedoLuminance, emissionLuminance) grid
    // for alias-free orbital globe and flat-map exposure metering.
    std::uint32_t coarseExposureLongitudeBins = 0U;
    std::uint32_t coarseExposureSineLatitudeBins = 0U;
    std::vector<glm::vec2> coarseExposureLuminanceGrid;

    PlanetSurfaceMapLayer temperatureLayer;
    PlanetSurfaceMapLayer ironFractionLayer;
    PlanetSurfaceMapLayer pressureLayer;
    PlanetSurfaceMapLayer densityLayer;
    PlanetSurfaceMapLayer liquidFractionLayer;
    PlanetSurfaceMapLayer gravityLayer;
    PlanetSurfaceMapLayer elevationLayer;
    PlanetSurfaceMapLayer crustalMotionLayer;
    PlanetSurfaceMapLayer crustalStrainLayer;

    std::vector<glm::vec4> tangentVectorsAndStrengths;
    std::vector<glm::vec4> edgeOverlayColorsAndWeights;
};

[[nodiscard]] inline const PlanetSurfaceMapLayer* selectPlanetSurfaceMapLayer(
    const PlanetSurfaceMap& surfaceMap, engine::camera::OrbitalDiagnosticOverlayMode mode) noexcept {
    switch (mode) {
    case engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface:
        return nullptr;
    case engine::camera::OrbitalDiagnosticOverlayMode::Temperature:
        return &surfaceMap.temperatureLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::IronFraction:
        return &surfaceMap.ironFractionLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::Pressure:
        return &surfaceMap.pressureLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::Density:
        return &surfaceMap.densityLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::LiquidFraction:
        return &surfaceMap.liquidFractionLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::Gravity:
        return &surfaceMap.gravityLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::Elevation:
        return &surfaceMap.elevationLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::CrustalMotion:
        return &surfaceMap.crustalMotionLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::CrustalStrain:
        return &surfaceMap.crustalStrainLayer;
    }
    return nullptr;
}

} // namespace derivean::render::world
