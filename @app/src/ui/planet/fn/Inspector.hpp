#pragma once

#include "planet/schema/PlanetFrame.hpp"
#include "ui/planet/schema/DeepTimeProgressEstimateState.hpp"

namespace Rml {
class ElementDocument;
} // namespace Rml

namespace derivean::application::ui {

void displayTimeline(Rml::ElementDocument& document, const PlanetFrame& frame, bool interactive,
                     DeepTimeProgressEstimateState& progressEstimateState, double monotonicNowSeconds);
void displayScale(Rml::ElementDocument& document, const PlanetFrame& frame);
void displayInspector(Rml::ElementDocument& document, const PlanetFrame& frame, bool interactive);
[[nodiscard]] const char* phaseLabel(const engine::planetRun::Status& status) noexcept;

} // namespace derivean::application::ui
