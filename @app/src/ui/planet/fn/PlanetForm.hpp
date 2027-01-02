#pragma once

#include "planet-run/fn/AgeYears.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/service/PlanetRun.hpp"

#include <cstdint>
#include <expected>
#include <string>
#include <string_view>

namespace Rml {
class ElementDocument;
} // namespace Rml

namespace derivean::application::ui {

[[nodiscard]] std::string ageLabel(const engine::planetRun::ExactYears& years);
[[nodiscard]] std::string timelineAgeLabel(const simulation::time::SampleTime& time);
[[nodiscard]] std::expected<std::uint64_t, std::string> readWholeNumber(std::string_view text, std::string_view name);
[[nodiscard]] std::expected<std::uint64_t, std::string> readClampedTargetStep(std::string_view text,
                                                                              std::uint64_t maximumStep);
[[nodiscard]] std::string percentage(std::uint64_t step, std::uint64_t count);
[[nodiscard]] std::expected<engine::planetRun::Configuration, std::string> readForm(Rml::ElementDocument& document);
void openForm(Rml::ElementDocument& document, const engine::planetRun::Configuration& configuration, bool replacing);
void refreshForm(Rml::ElementDocument& document, bool replacing);
void updatePlaybackButtonState(Rml::ElementDocument& document, const engine::planetRun::Status& status);

} // namespace derivean::application::ui
