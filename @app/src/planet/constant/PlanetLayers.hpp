#pragma once

#include "camera/schema/VectorOverlayMode.hpp"
#include "planet-view/schema/Layer.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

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

[[nodiscard]] constexpr std::optional<engine::planetView::Layer> findPlanetLayerByStringIdentifier(
    engine::stringIdentifier::StringIdentifier identifier) noexcept {
    using engine::planetView::Layer;
    using engine::stringIdentifier::makeCompileTimeStringIdentifier;
    switch (identifier.value) {
    case makeCompileTimeStringIdentifier("natural").value:
        return Layer::natural;
    case makeCompileTimeStringIdentifier("elevation").value:
        return Layer::elevation;
    case makeCompileTimeStringIdentifier("waterDepth").value:
        return Layer::waterDepth;
    case makeCompileTimeStringIdentifier("seaIce").value:
        return Layer::seaIce;
    case makeCompileTimeStringIdentifier("precipitation").value:
        return Layer::precipitation;
    case makeCompileTimeStringIdentifier("aridity").value:
        return Layer::aridity;
    case makeCompileTimeStringIdentifier("sedimentCover").value:
        return Layer::sedimentCover;
    case makeCompileTimeStringIdentifier("volcanicEdifices").value:
        return Layer::volcanicEdifices;
    case makeCompileTimeStringIdentifier("glacialErosion").value:
        return Layer::glacialErosion;
    case makeCompileTimeStringIdentifier("soilThickness").value:
        return Layer::soilThickness;
    case makeCompileTimeStringIdentifier("vegetationBiomass").value:
        return Layer::vegetationBiomass;
    case makeCompileTimeStringIdentifier("biogenicCarbonate").value:
        return Layer::biogenicCarbonate;
    case makeCompileTimeStringIdentifier("temperature").value:
        return Layer::temperature;
    case makeCompileTimeStringIdentifier("heatFlux").value:
        return Layer::heatFlux;
    case makeCompileTimeStringIdentifier("mantleFlow").value:
        return Layer::mantleFlow;
    case makeCompileTimeStringIdentifier("crustalMotion").value:
        return Layer::crustalMotion;
    case makeCompileTimeStringIdentifier("crustalStrain").value:
        return Layer::crustalStrain;
    case makeCompileTimeStringIdentifier("plasticDamage").value:
        return Layer::plasticDamage;
    case makeCompileTimeStringIdentifier("thermalLithosphere").value:
        return Layer::thermalLithosphere;
    case makeCompileTimeStringIdentifier("lowerCrustBasalt").value:
        return Layer::lowerCrustBasalt;
    case makeCompileTimeStringIdentifier("upperCrustFelsic").value:
        return Layer::upperCrustFelsic;
    case makeCompileTimeStringIdentifier("cratonicKeel").value:
        return Layer::cratonicKeel;
    case makeCompileTimeStringIdentifier("slabPull").value:
        return Layer::slabPull;
    case makeCompileTimeStringIdentifier("iron").value:
        return Layer::iron;
    case makeCompileTimeStringIdentifier("pressure").value:
        return Layer::pressure;
    case makeCompileTimeStringIdentifier("density").value:
        return Layer::density;
    case makeCompileTimeStringIdentifier("liquid").value:
        return Layer::liquid;
    case makeCompileTimeStringIdentifier("gravity").value:
        return Layer::gravity;
    default:
        return std::nullopt;
    }
}

[[nodiscard]] constexpr std::optional<engine::planetView::Layer> findPlanetLayerByKey(std::string_view key) noexcept {
    const auto matched = findPlanetLayerByStringIdentifier(engine::stringIdentifier::hashStringIdentifier(key));
    if (matched.has_value()) {
        for (const auto& [layer, name] : planetLayers) {
            if (layer == *matched && name == key) {
                return matched;
            }
        }
    }
    return std::nullopt;
}

[[nodiscard]] constexpr std::optional<engine::camera::VectorOverlayMode> findPlanetVectorOverlayByStringIdentifier(
    engine::stringIdentifier::StringIdentifier identifier) noexcept {
    using engine::camera::VectorOverlayMode;
    using engine::stringIdentifier::makeCompileTimeStringIdentifier;
    switch (identifier.value) {
    case makeCompileTimeStringIdentifier("none").value:
        return VectorOverlayMode::None;
    case makeCompileTimeStringIdentifier("mantleVelocity").value:
        return VectorOverlayMode::MantleVelocity;
    case makeCompileTimeStringIdentifier("plateVelocity").value:
        return VectorOverlayMode::PlateVelocity;
    case makeCompileTimeStringIdentifier("slabPull").value:
        return VectorOverlayMode::SlabPull;
    case makeCompileTimeStringIdentifier("ridgePush").value:
        return VectorOverlayMode::RidgePush;
    default:
        return std::nullopt;
    }
}

[[nodiscard]] constexpr std::optional<engine::camera::VectorOverlayMode> findPlanetVectorOverlayByKey(
    std::string_view key) noexcept {
    const auto matched = findPlanetVectorOverlayByStringIdentifier(engine::stringIdentifier::hashStringIdentifier(key));
    if (matched.has_value()) {
        for (const auto& [mode, name] : planetVectorOverlays) {
            if (mode == *matched && name == key) {
                return matched;
            }
        }
    }
    return std::nullopt;
}

} // namespace derivean::application
