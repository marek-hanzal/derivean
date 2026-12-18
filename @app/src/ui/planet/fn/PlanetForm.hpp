#pragma once
#include "planet-initialization/schema/PhysicsStage.hpp"
#include "planet-run/fn/AgeYears.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include <RmlUi/Core/ElementDocument.h>

namespace derivean::application::ui {
[[nodiscard]] std::string ageLabel(const engine::planetRun::ExactYears& years);
[[nodiscard]] std::string timelineAgeLabel(const simulation::time::SampleTime& time);
[[nodiscard]] std::expected<std::uint64_t, std::string> readWholeNumber(std::string_view text, std::string_view name);
[[nodiscard]] std::expected<double, std::string> readDepth(std::string_view text);
[[nodiscard]] std::string percentage(std::uint64_t step, std::uint64_t count);
[[nodiscard]] std::expected<engine::planetRun::Configuration, std::string> readForm(Rml::ElementDocument& document);
void setFormPhysicsStage(Rml::ElementDocument& document, simulation::planetInitialization::PhysicsStage stage);
[[nodiscard]] simulation::planetInitialization::PhysicsStage readFormPhysicsStage(Rml::ElementDocument& document);
void openForm(Rml::ElementDocument& document, const engine::planetRun::Configuration& configuration, bool replacing);
void refreshForm(Rml::ElementDocument& document, bool replacing);
void updateRunToButtonState(Rml::ElementDocument& document, const engine::planetRun::Status& status);
void updateDepthButtonState(Rml::ElementDocument& document);
} // namespace derivean::application::ui
