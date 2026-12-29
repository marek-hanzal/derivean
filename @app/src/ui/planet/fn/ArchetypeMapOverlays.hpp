#pragma once

#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/PlanetArchetypeCatalog.hpp"
#include "ui/schema/ProjectedArchetypePin.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <array>
#include <cstdint>
#include <optional>
#include <span>
#include <string_view>

namespace derivean::application::ui {

void renderArchetypePinLayer(Rml::ElementDocument& document,
                             const engine::terrainArchetypes::PlanetArchetypeCatalog* catalog,
                             std::span<const ProjectedArchetypePin> projectedPins, std::string_view activePinIdentifier,
                             bool visible);

void renderArchetypePopover(Rml::ElementDocument& document,
                            const engine::terrainArchetypes::PlanetArchetypeCatalog* catalog,
                            const ProjectedArchetypePin* activePin, double stageWidthLogical, double stageHeightLogical,
                            bool visible);

void renderArchetypesPanel(
    Rml::ElementDocument& document, const engine::terrainArchetypes::PlanetArchetypeCatalog* catalog,
    const std::array<bool, engine::terrainArchetypes::archetypeIdentifierCount>& enabledArchetypes,
    bool effectivePinsVisible, std::optional<std::uint32_t> selectedColumnIndex, bool visible);

} // namespace derivean::application::ui
