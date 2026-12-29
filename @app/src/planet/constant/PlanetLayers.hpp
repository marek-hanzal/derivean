#pragma once

#include "camera/schema/VectorOverlayMode.hpp"
#include "planet-view/schema/Layer.hpp"

#include <array>
#include <optional>
#include <string_view>
#include <utility>

namespace derivean::application {

using PlanetLayerName = std::pair<engine::planetView::Layer, std::string_view>;
inline constexpr std::array<PlanetLayerName, 28> planetLayers{{
    {engine::planetView::Layer::natural, "natural"},
    {engine::planetView::Layer::elevation, "elevation"},
    {engine::planetView::Layer::waterDepth, "waterDepth"},
    {engine::planetView::Layer::seaIce, "seaIce"},
    {engine::planetView::Layer::precipitation, "precipitation"},
    {engine::planetView::Layer::aridity, "aridity"},
    {engine::planetView::Layer::sedimentCover, "sedimentCover"},
    {engine::planetView::Layer::volcanicEdifices, "volcanicEdifices"},
    {engine::planetView::Layer::glacialErosion, "glacialErosion"},
    {engine::planetView::Layer::soilThickness, "soilThickness"},
    {engine::planetView::Layer::vegetationBiomass, "vegetationBiomass"},
    {engine::planetView::Layer::biogenicCarbonate, "biogenicCarbonate"},
    {engine::planetView::Layer::temperature, "temperature"},
    {engine::planetView::Layer::heatFlux, "heatFlux"},
    {engine::planetView::Layer::mantleFlow, "mantleFlow"},
    {engine::planetView::Layer::crustalMotion, "crustalMotion"},
    {engine::planetView::Layer::crustalStrain, "crustalStrain"},
    {engine::planetView::Layer::plasticDamage, "plasticDamage"},
    {engine::planetView::Layer::thermalLithosphere, "thermalLithosphere"},
    {engine::planetView::Layer::lowerCrustBasalt, "lowerCrustBasalt"},
    {engine::planetView::Layer::upperCrustFelsic, "upperCrustFelsic"},
    {engine::planetView::Layer::cratonicKeel, "cratonicKeel"},
    {engine::planetView::Layer::slabPull, "slabPull"},
    {engine::planetView::Layer::iron, "iron"},
    {engine::planetView::Layer::pressure, "pressure"},
    {engine::planetView::Layer::density, "density"},
    {engine::planetView::Layer::liquid, "liquid"},
    {engine::planetView::Layer::gravity, "gravity"},
}};

inline constexpr std::array<PlanetLayerName, 21> mapDrawerLayers{{
    {engine::planetView::Layer::natural, "natural"},
    {engine::planetView::Layer::elevation, "elevation"},
    {engine::planetView::Layer::waterDepth, "waterDepth"},
    {engine::planetView::Layer::temperature, "temperature"},
    {engine::planetView::Layer::seaIce, "seaIce"},
    {engine::planetView::Layer::precipitation, "precipitation"},
    {engine::planetView::Layer::aridity, "aridity"},
    {engine::planetView::Layer::vegetationBiomass, "vegetationBiomass"},
    {engine::planetView::Layer::soilThickness, "soilThickness"},
    {engine::planetView::Layer::sedimentCover, "sedimentCover"},
    {engine::planetView::Layer::upperCrustFelsic, "upperCrustFelsic"},
    {engine::planetView::Layer::lowerCrustBasalt, "lowerCrustBasalt"},
    {engine::planetView::Layer::cratonicKeel, "cratonicKeel"},
    {engine::planetView::Layer::thermalLithosphere, "thermalLithosphere"},
    {engine::planetView::Layer::crustalMotion, "crustalMotion"},
    {engine::planetView::Layer::crustalStrain, "crustalStrain"},
    {engine::planetView::Layer::plasticDamage, "plasticDamage"},
    {engine::planetView::Layer::volcanicEdifices, "volcanicEdifices"},
    {engine::planetView::Layer::heatFlux, "heatFlux"},
    {engine::planetView::Layer::mantleFlow, "mantleFlow"},
    {engine::planetView::Layer::liquid, "liquid"},
}};

using PlanetVectorOverlayName = std::pair<engine::camera::VectorOverlayMode, std::string_view>;
inline constexpr std::array<PlanetVectorOverlayName, 5> planetVectorOverlays{{
    {engine::camera::VectorOverlayMode::None, "none"},
    {engine::camera::VectorOverlayMode::MantleVelocity, "mantleVelocity"},
    {engine::camera::VectorOverlayMode::PlateVelocity, "plateVelocity"},
    {engine::camera::VectorOverlayMode::SlabPull, "slabPull"},
    {engine::camera::VectorOverlayMode::RidgePush, "ridgePush"},
}};

[[nodiscard]] constexpr std::optional<engine::planetView::Layer> findPlanetLayerByKey(std::string_view key) noexcept {
    for (const auto& [layer, name] : planetLayers) {
        if (name == key) {
            return layer;
        }
    }
    return std::nullopt;
}

[[nodiscard]] constexpr std::optional<engine::camera::VectorOverlayMode> findPlanetVectorOverlayByKey(
    std::string_view key) noexcept {
    for (const auto& [mode, name] : planetVectorOverlays) {
        if (name == key) {
            return mode;
        }
    }
    return std::nullopt;
}

} // namespace derivean::application
