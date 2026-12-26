#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "camera/schema/VectorOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapBuildOptions.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapLayer.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "thermal-globe/schema/PackedGlobeVoronoiTopology.hpp"
#include "thermal-globe/schema/PrePackedGlobeVisuals.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <memory>
#include <span>
#include <vector>

namespace derivean::render::world {

struct PlanetSurfaceMap {
    std::shared_ptr<const derivean::world::voronoiSphere::VoronoiSphereGrid> grid;
    // Pre-packed GPU Voronoi topology + BVH cached per VoronoiSphereGrid on the background map worker.
    std::shared_ptr<const PackedGlobeVoronoiTopology> packedTopology;
    // Background-packed per-cell visual and edge overlay buffers for the active build options.
    std::shared_ptr<const PrePackedGlobeVisuals> prePackedVisuals;
    // Authoritative relief snapshot backing asynchronous cube-face quadtree LOD tile baking (null on synthetic maps).
    std::shared_ptr<const engine::surfaceExplorer::AuthoritativeCrustalReliefData> authoritativeRelief;
    std::uint64_t visualRevision = 0U;
    std::uint64_t buildSerial = 0U;
    double meanSurfaceRadiusMeters = 6.371e6;
    double seaLevelReferenceMeters = 0.0;
    double elevationNegativeBoundMeters = -10'000.0;
    double elevationPositiveBoundMeters = 10'000.0;
    double meanSurfaceTemperatureKelvin = 1350.0;
    double surfaceAtmosphericPressureScale = 0.0;
    double atmosphericScaleHeightMeters = 8400.0;
    AtmosphericOpticalUniforms atmosphericOptics{};

    // Natural surface per-column visual data: xyz = matte linear diffuse albedoRGB, w = temperatureKelvin.
    std::vector<glm::vec4> naturalAlbedoAndTemperature;
    // Authoritative visible surface relief per column (water equipotential over wet oceans, bedrock on dry land):
    // xyz = tangent elevation gradient, w = surfaceElevationMeters.
    std::vector<glm::vec4> surfaceReliefGradientsAndElevations;
    // Solid bedrock elevation gradients populated when surface water exists so the Elevation diagnostic layer retains
    // full mid-ocean ridge, trench, and continental-slope bathymetric hillshading while Natural oceans stay flat.
    std::vector<glm::vec4> bedrockReliefGradientsAndElevations;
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
    PlanetSurfaceMapLayer heatFluxLayer;
    PlanetSurfaceMapLayer lowerCrustBasaltLayer;
    PlanetSurfaceMapLayer upperCrustFelsicLayer;
    PlanetSurfaceMapLayer thermalLithosphereLayer;
    PlanetSurfaceMapLayer plasticDamageLayer;
    PlanetSurfaceMapLayer cratonicKeelLayer;
    PlanetSurfaceMapLayer slabPullLayer;
    PlanetSurfaceMapLayer mantleFlowLayer;
    PlanetSurfaceMapLayer waterDepthLayer;
    PlanetSurfaceMapLayer seaIceLayer;
    PlanetSurfaceMapLayer precipitationLayer;
    PlanetSurfaceMapLayer aridityLayer;
    PlanetSurfaceMapLayer sedimentCoverLayer;
    PlanetSurfaceMapLayer volcanicEdificesLayer;
    PlanetSurfaceMapLayer glacialErosionLayer;
    PlanetSurfaceMapLayer soilThicknessLayer;
    PlanetSurfaceMapLayer vegetationBiomassLayer;
    PlanetSurfaceMapLayer biogenicCarbonateLayer;

    // World-space tangent vector overlays per cell: xyz = unit tangent orthogonal to surface normal, w = strength
    // [0,1].
    std::vector<glm::vec4> plateVelocityVectors;
    std::vector<glm::vec4> slabPullVectors;
    std::vector<glm::vec4> ridgePushVectors;
    std::vector<glm::vec4> mantleVelocityVectors;
    std::vector<glm::vec4> edgeOverlayColorsAndWeights;
    std::uint8_t builtVectorOverlayMask = 0U;
    bool allDiagnosticLayersBuilt = false;
    bool hasFullProcessRelief = false;
};

[[nodiscard]] inline std::uint8_t vectorOverlayBuildMaskBit(engine::camera::VectorOverlayMode mode) noexcept {
    switch (mode) {
    case engine::camera::VectorOverlayMode::None:
        return 0U;
    case engine::camera::VectorOverlayMode::PlateVelocity:
        return 1U << 0U;
    case engine::camera::VectorOverlayMode::SlabPull:
        return 1U << 1U;
    case engine::camera::VectorOverlayMode::RidgePush:
        return 1U << 2U;
    case engine::camera::VectorOverlayMode::MantleVelocity:
        return 1U << 3U;
    }
    return 0U;
}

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
    case engine::camera::OrbitalDiagnosticOverlayMode::HeatFlux:
        return &surfaceMap.heatFluxLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::LowerCrustBasalt:
        return &surfaceMap.lowerCrustBasaltLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::UpperCrustFelsic:
        return &surfaceMap.upperCrustFelsicLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::ThermalLithosphere:
        return &surfaceMap.thermalLithosphereLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::PlasticDamage:
        return &surfaceMap.plasticDamageLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::CratonicKeel:
        return &surfaceMap.cratonicKeelLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::SlabPull:
        return &surfaceMap.slabPullLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::MantleFlow:
        return &surfaceMap.mantleFlowLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::WaterDepth:
        return &surfaceMap.waterDepthLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::SeaIce:
        return &surfaceMap.seaIceLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::Precipitation:
        return &surfaceMap.precipitationLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::Aridity:
        return &surfaceMap.aridityLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::SedimentCover:
        return &surfaceMap.sedimentCoverLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::VolcanicEdifices:
        return &surfaceMap.volcanicEdificesLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::GlacialErosion:
        return &surfaceMap.glacialErosionLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::SoilThickness:
        return &surfaceMap.soilThicknessLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::VegetationBiomass:
        return &surfaceMap.vegetationBiomassLayer;
    case engine::camera::OrbitalDiagnosticOverlayMode::BiogenicCarbonate:
        return &surfaceMap.biogenicCarbonateLayer;
    }
    return nullptr;
}

[[nodiscard]] inline std::span<const glm::vec4> selectPlanetSurfaceMapVectorOverlay(
    const PlanetSurfaceMap& surfaceMap, engine::camera::VectorOverlayMode mode) noexcept {
    switch (mode) {
    case engine::camera::VectorOverlayMode::None:
        return {};
    case engine::camera::VectorOverlayMode::PlateVelocity:
        return surfaceMap.plateVelocityVectors;
    case engine::camera::VectorOverlayMode::SlabPull:
        return surfaceMap.slabPullVectors;
    case engine::camera::VectorOverlayMode::RidgePush:
        return surfaceMap.ridgePushVectors;
    case engine::camera::VectorOverlayMode::MantleVelocity:
        return surfaceMap.mantleVelocityVectors;
    }
    return {};
}

[[nodiscard]] inline bool isPlanetSurfaceMapViewReady(const PlanetSurfaceMap& surfaceMap,
                                                      engine::camera::OrbitalDiagnosticOverlayMode overlayMode,
                                                      engine::camera::VectorOverlayMode vectorOverlayMode,
                                                      bool requireFullProcessRelief = false) noexcept {
    if ((requireFullProcessRelief || overlayRequiresFullProcessRelief(overlayMode, vectorOverlayMode)) &&
        !surfaceMap.hasFullProcessRelief) {
        return false;
    }
    if (surfaceMap.allDiagnosticLayersBuilt) {
        return true;
    }
    if (overlayMode != engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface) {
        const auto* layer = selectPlanetSurfaceMapLayer(surfaceMap, overlayMode);
        if (layer == nullptr || layer->colorsAndScalars.empty()) {
            return false;
        }
    }
    if (vectorOverlayMode != engine::camera::VectorOverlayMode::None) {
        const std::uint8_t requiredBit = vectorOverlayBuildMaskBit(vectorOverlayMode);
        if ((surfaceMap.builtVectorOverlayMask & requiredBit) == 0U) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::render::world
