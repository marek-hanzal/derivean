#pragma once
#include <RmlUi/Core/ElementDocument.h>

namespace derivean::application {
struct PlanetFrame;

namespace ui {
void displayMap(Rml::ElementDocument& document, const PlanetFrame& frame);
} // namespace ui
} // namespace derivean::application
