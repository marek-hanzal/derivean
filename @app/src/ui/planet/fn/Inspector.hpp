#pragma once
#include "planet/schema/PlanetFrame.hpp"
#include <RmlUi/Core/ElementDocument.h>
#include <array>

namespace derivean::application::ui {
using engine::planetView::Layer;
inline constexpr std::array layers{Layer::iron,
                                   Layer::temperature,
                                   Layer::pressure,
                                   Layer::density,
                                   Layer::liquid,
                                   Layer::gravity,
                                   Layer::pressureAcceleration,
                                   Layer::gravityAcceleration,
                                   Layer::resultantAcceleration,
                                   Layer::speed};
inline constexpr std::array layerControls{"iron",
                                          "temperature",
                                          "pressure",
                                          "density",
                                          "liquid",
                                          "gravity",
                                          "pressureAcceleration",
                                          "gravityAcceleration",
                                          "resultantAcceleration",
                                          "speed"};
static_assert(layers.size() == layerControls.size());

void displayInspector(Rml::ElementDocument& document, const PlanetFrame& frame, bool interactive);
void displayScale(Rml::ElementDocument& document, const engine::planetView::Projection& projection,
                  const std::optional<engine::planetView::Reading>& reading);
} // namespace derivean::application::ui
