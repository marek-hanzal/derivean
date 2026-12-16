#pragma once

#include "planet-view/schema/Layer.hpp"

#include <array>
#include <string_view>
#include <utility>

namespace derivean::application {

using PlanetLayerName = std::pair<engine::planetView::Layer, std::string_view>;
inline constexpr std::array<PlanetLayerName, 10> planetLayers{{
    {engine::planetView::Layer::natural, "natural"},
    {engine::planetView::Layer::elevation, "elevation"},
    {engine::planetView::Layer::crustalMotion, "crustalMotion"},
    {engine::planetView::Layer::crustalStrain, "crustalStrain"},
    {engine::planetView::Layer::temperature, "temperature"},
    {engine::planetView::Layer::iron, "iron"},
    {engine::planetView::Layer::pressure, "pressure"},
    {engine::planetView::Layer::density, "density"},
    {engine::planetView::Layer::liquid, "liquid"},
    {engine::planetView::Layer::gravity, "gravity"},
}};

} // namespace derivean::application
