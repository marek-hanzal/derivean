#pragma once

#include "camera/schema/VectorOverlayMode.hpp"
#include "planet-poi/schema/PlacedAtlasLabel.hpp"
#include "planet-poi/schema/PlanetPointOfInterestCatalog.hpp"
#include "planet-poi/schema/PointOfInterestCluster.hpp"
#include "planet-poi/schema/PointOfInterestFilter.hpp"
#include "planet-run/schema/SurfaceLandingAvailability.hpp"
#include "planet-view/schema/Layer.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <span>

namespace Rml {
class ElementDocument;
} // namespace Rml

namespace derivean::application::ui {

void renderAtlasLabelLayer(Rml::ElementDocument& document,
                           std::span<const engine::planetPointOfInterest::PlacedAtlasLabel> labels, bool visible);

void renderPointOfInterestLayer(Rml::ElementDocument& document,
                                std::span<const engine::planetPointOfInterest::PointOfInterestCluster> clusters,
                                engine::stringIdentifier::StringIdentifier activeClusterIdentifier, bool visible);

void renderPointOfInterestPopover(Rml::ElementDocument& document,
                                  const engine::planetPointOfInterest::PlanetPointOfInterestCatalog* catalog,
                                  const engine::planetPointOfInterest::PointOfInterestCluster* cluster,
                                  double stageWidthLogical, double stageHeightLogical, bool surfaceActive,
                                  const engine::planetRun::SurfaceLandingAvailability& surfaceLanding);

void renderLegendPanel(Rml::ElementDocument& document,
                       const engine::planetPointOfInterest::PlanetPointOfInterestCatalog* catalog,
                       const engine::planetPointOfInterest::PointOfInterestFilter& filter, bool atlasLabelsVisible,
                       bool bolideMarkersVisible, bool hasUpcomingBolide, bool visible);

void renderMapLayersPanel(Rml::ElementDocument& document, engine::planetView::Layer activeLayer, bool flatMapActive,
                          bool contoursVisible, bool visible);

} // namespace derivean::application::ui
