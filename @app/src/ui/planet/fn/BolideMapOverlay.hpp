#pragma once

#include "planet-run/schema/SurfaceLandingAvailability.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/ProjectBolideMapMarker.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"

#include <string>

namespace Rml {
class ElementDocument;
} // namespace Rml

namespace derivean::application::ui {

[[nodiscard]] std::string formatBolideCountdownLabel(double leadTimeSeconds, bool includeTenths = false);

[[nodiscard]] std::string formatInboundBolideHudSummary(
    const engine::surfaceBolides::ActiveInboundBolideWarning& warning);

void renderIncomingBolideMarkerLayer(Rml::ElementDocument& document,
                                     const engine::surfaceBolides::UpcomingBolideForecast* forecast,
                                     const engine::surfaceBolides::ProjectedBolideMapMarker* projectedMarker,
                                     const engine::surfaceBolides::ExactBolideTimestamp& currentTimestamp,
                                     double stageWidthLogical, double stageHeightLogical, bool popoverOpen,
                                     bool visible);

void renderIncomingBolidePopover(Rml::ElementDocument& document,
                                 const engine::surfaceBolides::UpcomingBolideForecast* forecast,
                                 const engine::surfaceBolides::ProjectedBolideMapMarker* projectedMarker,
                                 const engine::surfaceBolides::ExactBolideTimestamp& currentTimestamp,
                                 double stageWidthLogical, double stageHeightLogical, bool surfaceActive,
                                 const engine::planetRun::SurfaceLandingAvailability& surfaceLanding, bool visible);

} // namespace derivean::application::ui
