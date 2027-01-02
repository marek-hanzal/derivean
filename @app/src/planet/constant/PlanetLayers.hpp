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

[[nodiscard]] constexpr std::optional<std::size_t> findPlanetLayerIndexByStringIdentifier(
    engine::stringIdentifier::StringIdentifier identifier) noexcept {
    using engine::stringIdentifier::makeCompileTimeStringIdentifier;
    switch (identifier.value) {
    case makeCompileTimeStringIdentifier("natural").value:
        return 0U;
    case makeCompileTimeStringIdentifier("elevation").value:
        return 1U;
    case makeCompileTimeStringIdentifier("waterDepth").value:
        return 2U;
    case makeCompileTimeStringIdentifier("seaIce").value:
        return 3U;
    case makeCompileTimeStringIdentifier("precipitation").value:
        return 4U;
    case makeCompileTimeStringIdentifier("aridity").value:
        return 5U;
    case makeCompileTimeStringIdentifier("sedimentCover").value:
        return 6U;
    case makeCompileTimeStringIdentifier("volcanicEdifices").value:
        return 7U;
    case makeCompileTimeStringIdentifier("glacialErosion").value:
        return 8U;
    case makeCompileTimeStringIdentifier("soilThickness").value:
        return 9U;
    case makeCompileTimeStringIdentifier("vegetationBiomass").value:
        return 10U;
    case makeCompileTimeStringIdentifier("biogenicCarbonate").value:
        return 11U;
    case makeCompileTimeStringIdentifier("temperature").value:
        return 12U;
    case makeCompileTimeStringIdentifier("heatFlux").value:
        return 13U;
    case makeCompileTimeStringIdentifier("mantleFlow").value:
        return 14U;
    case makeCompileTimeStringIdentifier("crustalMotion").value:
        return 15U;
    case makeCompileTimeStringIdentifier("crustalStrain").value:
        return 16U;
    case makeCompileTimeStringIdentifier("plasticDamage").value:
        return 17U;
    case makeCompileTimeStringIdentifier("thermalLithosphere").value:
        return 18U;
    case makeCompileTimeStringIdentifier("lowerCrustBasalt").value:
        return 19U;
    case makeCompileTimeStringIdentifier("upperCrustFelsic").value:
        return 20U;
    case makeCompileTimeStringIdentifier("cratonicKeel").value:
        return 21U;
    case makeCompileTimeStringIdentifier("slabPull").value:
        return 22U;
    case makeCompileTimeStringIdentifier("iron").value:
        return 23U;
    case makeCompileTimeStringIdentifier("pressure").value:
        return 24U;
    case makeCompileTimeStringIdentifier("density").value:
        return 25U;
    case makeCompileTimeStringIdentifier("liquid").value:
        return 26U;
    case makeCompileTimeStringIdentifier("gravity").value:
        return 27U;
    default:
        return std::nullopt;
    }
}

[[nodiscard]] constexpr std::optional<engine::planetView::Layer> findPlanetLayerByStringIdentifier(
    engine::stringIdentifier::StringIdentifier identifier) noexcept {
    const auto matchedIndex = findPlanetLayerIndexByStringIdentifier(identifier);
    return matchedIndex.has_value() ? std::optional<engine::planetView::Layer>{planetLayers[*matchedIndex].first}
                                    : std::nullopt;
}

[[nodiscard]] constexpr std::optional<engine::planetView::Layer> findPlanetLayerByKey(std::string_view key) noexcept {
    const auto matchedIndex =
        findPlanetLayerIndexByStringIdentifier(engine::stringIdentifier::hashStringIdentifier(key));
    if (matchedIndex.has_value() && planetLayers[*matchedIndex].second == key) {
        return planetLayers[*matchedIndex].first;
    }
    return std::nullopt;
}

[[nodiscard]] constexpr std::optional<std::size_t> findPlanetVectorOverlayIndexByStringIdentifier(
    engine::stringIdentifier::StringIdentifier identifier) noexcept {
    using engine::stringIdentifier::makeCompileTimeStringIdentifier;
    switch (identifier.value) {
    case makeCompileTimeStringIdentifier("none").value:
        return 0U;
    case makeCompileTimeStringIdentifier("mantleVelocity").value:
        return 1U;
    case makeCompileTimeStringIdentifier("plateVelocity").value:
        return 2U;
    case makeCompileTimeStringIdentifier("slabPull").value:
        return 3U;
    case makeCompileTimeStringIdentifier("ridgePush").value:
        return 4U;
    default:
        return std::nullopt;
    }
}

[[nodiscard]] constexpr std::optional<engine::camera::VectorOverlayMode> findPlanetVectorOverlayByStringIdentifier(
    engine::stringIdentifier::StringIdentifier identifier) noexcept {
    const auto matchedIndex = findPlanetVectorOverlayIndexByStringIdentifier(identifier);
    return matchedIndex.has_value()
               ? std::optional<engine::camera::VectorOverlayMode>{planetVectorOverlays[*matchedIndex].first}
               : std::nullopt;
}

[[nodiscard]] constexpr std::optional<engine::camera::VectorOverlayMode> findPlanetVectorOverlayByKey(
    std::string_view key) noexcept {
    const auto matchedIndex =
        findPlanetVectorOverlayIndexByStringIdentifier(engine::stringIdentifier::hashStringIdentifier(key));
    if (matchedIndex.has_value() && planetVectorOverlays[*matchedIndex].second == key) {
        return planetVectorOverlays[*matchedIndex].first;
    }
    return std::nullopt;
}

static_assert(engine::stringIdentifier::verifyUniqueStringIdentifierTable(
    planetLayers,
    [](const PlanetLayerName& entry) noexcept {
        return engine::stringIdentifier::hashStringIdentifier(entry.second);
    },
    [](const PlanetLayerName& entry) noexcept {
        return entry.second;
    }));
static_assert(engine::stringIdentifier::verifyUniqueStringIdentifierTable(
    planetVectorOverlays,
    [](const PlanetVectorOverlayName& entry) noexcept {
        return engine::stringIdentifier::hashStringIdentifier(entry.second);
    },
    [](const PlanetVectorOverlayName& entry) noexcept {
        return entry.second;
    }));
static_assert([]() constexpr {
    for (const auto& [layer, name] : planetLayers) {
        if (findPlanetLayerByKey(name) != layer) {
            return false;
        }
    }
    for (const auto& [mode, name] : planetVectorOverlays) {
        if (findPlanetVectorOverlayByKey(name) != mode) {
            return false;
        }
    }
    return true;
}());

} // namespace derivean::application
