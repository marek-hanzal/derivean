#pragma once

#include "planet-run/schema/SurfaceLandingAvailability.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/PlanetArchetypeCatalog.hpp"
#include "ui/schema/ProjectedArchetypePin.hpp"

#include <array>
#include <span>

namespace Rml {
class ElementDocument;
} // namespace Rml

namespace derivean::application::ui {

void renderArchetypePinLayer(Rml::ElementDocument& document,
                             const engine::terrainArchetypes::PlanetArchetypeCatalog* catalog,
                             std::span<const ProjectedArchetypePin> projectedPins,
                             engine::stringIdentifier::StringIdentifier activePinIdentifier, bool visible);

void renderArchetypePopover(Rml::ElementDocument& document,
                            const engine::terrainArchetypes::PlanetArchetypeCatalog* catalog,
                            const ProjectedArchetypePin* activePin, double stageWidthLogical, double stageHeightLogical,
                            bool surfaceActive, const engine::planetRun::SurfaceLandingAvailability& surfaceLanding,
                            bool visible);

void renderArchetypesPanel(
    Rml::ElementDocument& document, const engine::terrainArchetypes::PlanetArchetypeCatalog* catalog,
    const std::array<bool, engine::terrainArchetypes::archetypeIdentifierCount>& enabledArchetypes,
    bool effectivePinsVisible, bool visible);

} // namespace derivean::application::ui
