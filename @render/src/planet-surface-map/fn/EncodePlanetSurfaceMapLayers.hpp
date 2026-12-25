#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapBuildOptions.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapScalarBuffers.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"

#include <cstddef>
#include <functional>
#include <optional>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::render::world {

inline constexpr std::size_t planetSurfaceMapDiagnosticLayerCount = 27U;

[[nodiscard]] constexpr std::optional<std::size_t> mapOverlayModeToDiagnosticLayerIndex(
    engine::camera::OrbitalDiagnosticOverlayMode overlayMode) noexcept {
    using engine::camera::OrbitalDiagnosticOverlayMode;
    switch (overlayMode) {
    case OrbitalDiagnosticOverlayMode::NaturalSurface:
        return std::nullopt;
    case OrbitalDiagnosticOverlayMode::Temperature:
        return 0U;
    case OrbitalDiagnosticOverlayMode::IronFraction:
        return 1U;
    case OrbitalDiagnosticOverlayMode::Pressure:
        return 2U;
    case OrbitalDiagnosticOverlayMode::Density:
        return 3U;
    case OrbitalDiagnosticOverlayMode::LiquidFraction:
        return 4U;
    case OrbitalDiagnosticOverlayMode::Gravity:
        return 5U;
    case OrbitalDiagnosticOverlayMode::Elevation:
        return 6U;
    case OrbitalDiagnosticOverlayMode::CrustalMotion:
        return 7U;
    case OrbitalDiagnosticOverlayMode::CrustalStrain:
        return 8U;
    case OrbitalDiagnosticOverlayMode::HeatFlux:
        return 9U;
    case OrbitalDiagnosticOverlayMode::LowerCrustBasalt:
        return 10U;
    case OrbitalDiagnosticOverlayMode::UpperCrustFelsic:
        return 11U;
    case OrbitalDiagnosticOverlayMode::ThermalLithosphere:
        return 12U;
    case OrbitalDiagnosticOverlayMode::PlasticDamage:
        return 13U;
    case OrbitalDiagnosticOverlayMode::CratonicKeel:
        return 14U;
    case OrbitalDiagnosticOverlayMode::SlabPull:
        return 15U;
    case OrbitalDiagnosticOverlayMode::MantleFlow:
        return 16U;
    case OrbitalDiagnosticOverlayMode::WaterDepth:
        return 17U;
    case OrbitalDiagnosticOverlayMode::SeaIce:
        return 18U;
    case OrbitalDiagnosticOverlayMode::Precipitation:
        return 19U;
    case OrbitalDiagnosticOverlayMode::Aridity:
        return 20U;
    case OrbitalDiagnosticOverlayMode::SedimentCover:
        return 21U;
    case OrbitalDiagnosticOverlayMode::VolcanicEdifices:
        return 22U;
    case OrbitalDiagnosticOverlayMode::GlacialErosion:
        return 23U;
    case OrbitalDiagnosticOverlayMode::SoilThickness:
        return 24U;
    case OrbitalDiagnosticOverlayMode::VegetationBiomass:
        return 25U;
    case OrbitalDiagnosticOverlayMode::BiogenicCarbonate:
        return 26U;
    }
    return std::nullopt;
}

// Encodes requested diagnostic scalar map layers and tangent vector overlays into surfaceMap.
// Returns false if cancelled before completion.
[[nodiscard]] bool populatePlanetSurfaceMapDiagnosticLayers(
    PlanetSurfaceMap& surfaceMap, const simulation::planetColumns::PlanetColumns& columns,
    const engine::surfaceExplorer::AuthoritativeCrustalReliefData& extractedRelief,
    const PlanetSurfaceMapScalarBuffers& scalarBuffers, const PlanetSurfaceMapBuildOptions& buildOptions,
    core::WorkQueue* workQueue, const std::function<bool()>& shouldCancel);

} // namespace derivean::render::world
