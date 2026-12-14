#pragma once
#include <RmlUi/Core/ElementDocument.h>
#include <string>

namespace derivean::application {
struct LocalTerrainFrame;
struct PlanetFrame;

namespace ui {
[[nodiscard]] std::string localTerrainStatus(const LocalTerrainFrame& terrain);
void displayLocalTerrain(Rml::ElementDocument& document, const PlanetFrame& frame);
} // namespace ui
} // namespace derivean::application
