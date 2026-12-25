#pragma once

#include "camera/schema/VectorOverlayMode.hpp"
#include "planet-poi/schema/PlacedAtlasLabel.hpp"
#include "planet-poi/schema/PlanetPointOfInterestCatalog.hpp"
#include "planet-poi/schema/PointOfInterestCluster.hpp"
#include "planet-poi/schema/PointOfInterestFilter.hpp"
#include "planet-view/schema/Layer.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <cstdint>
#include <optional>
#include <span>
#include <string_view>

namespace derivean::application::ui {

void renderAtlasLabelLayer(Rml::ElementDocument& document,
                           std::span<const engine::planetPointOfInterest::PlacedAtlasLabel> labels, bool visible);

void renderPointOfInterestLayer(Rml::ElementDocument& document,
                                std::span<const engine::planetPointOfInterest::PointOfInterestCluster> clusters,
                                std::string_view activeClusterIdentifier, bool visible);

void renderPointOfInterestPopover(Rml::ElementDocument& document,
                                  const engine::planetPointOfInterest::PlanetPointOfInterestCatalog* catalog,
                                  const engine::planetPointOfInterest::PointOfInterestCluster* cluster,
                                  double stageWidthLogical, double stageHeightLogical, bool surfaceActive);

void renderLegendPanel(Rml::ElementDocument& document,
                       const engine::planetPointOfInterest::PlanetPointOfInterestCatalog* catalog,
                       const engine::planetPointOfInterest::PointOfInterestFilter& filter, bool atlasLabelsVisible,
                       bool bolideMarkersVisible, bool hasUpcomingBolide,
                       std::optional<std::uint32_t> selectedColumnIndex, bool visible);

void renderMapLayersPanel(Rml::ElementDocument& document, engine::planetView::Layer activeLayer,
                          engine::camera::VectorOverlayMode activeVectorOverlay, bool flatMapActive,
                          bool contoursVisible, bool visible);

} // namespace derivean::application::ui
