#include "ui/planet/fn/PlanetForm.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"

#include <charconv>
#include <cmath>
#include <format>

namespace derivean::application::ui {
namespace {

[[nodiscard]] std::string formatTrimmedDecimal(double value) {
    std::string formatted = std::format("{:.2f}", value);
    if (formatted.find('.') != std::string::npos) {
        while (!formatted.empty() && formatted.back() == '0') {
            formatted.pop_back();
        }
        if (!formatted.empty() && formatted.back() == '.') {
            formatted.pop_back();
        }
    }
    return formatted;
}

[[nodiscard]] std::string formatCompactYears(double years) {
    if (!std::isfinite(years) || years <= 0.0) {
        return "0 yr";
    }
    if (years >= 999'995'000.0) {
        return std::format("{} Gyr", formatTrimmedDecimal(years * 1.0e-9));
    }
    if (years >= 999'995.0) {
        return std::format("{} Myr", formatTrimmedDecimal(years * 1.0e-6));
    }
    if (years >= 999.995) {
        return std::format("{} kyr", formatTrimmedDecimal(years * 1.0e-3));
    }
    if (years < 0.01) {
        return std::format("{:.3g} yr", years);
    }
    return std::format("{} yr", formatTrimmedDecimal(years));
}

} // namespace

std::string ageLabel(const engine::planetRun::ExactYears& years) {
    const double exactYears = years.toDouble();
    if (years.fractionalNumerator != 0U) {
        const double totalSeconds = exactYears * static_cast<double>(simulation::chronology::secondsPerJulianYear);
        if (totalSeconds < static_cast<double>(simulation::chronology::secondsPerJulianDay)) {
            return std::format("{:.3g} s", totalSeconds);
        }
    }
    return formatCompactYears(exactYears);
}

std::string timelineAgeLabel(const simulation::time::SampleTime& time) {
    constexpr std::uint64_t secondsPerYear = simulation::chronology::secondsPerJulianYear;
    constexpr std::uint64_t secondsPerDay = simulation::chronology::secondsPerJulianDay;
    constexpr std::uint64_t secondsPerHour = 3600U;
    constexpr std::uint64_t secondsPerMinute = 60U;

    const std::uint64_t wholeSeconds =
        time.elapsedSeconds.wholeSeconds >= 0 ? static_cast<std::uint64_t>(time.elapsedSeconds.wholeSeconds) : 0U;
    const std::uint64_t wholeYears = wholeSeconds / secondsPerYear;
    const std::uint64_t remainderSeconds = wholeSeconds % secondsPerYear;
    const bool hasSubYear = remainderSeconds > 0U || time.elapsedSeconds.fractionalNumerator > 0U;
    if (time.mode == simulation::time::TimeMode::DeepTime && !hasSubYear) {
        return ageLabel(engine::planetRun::ageYears(time));
    }

    const std::string yearPart = formatCompactYears(static_cast<double>(wholeYears));
    const std::uint64_t days = remainderSeconds / secondsPerDay;
    const std::uint64_t afterDays = remainderSeconds % secondsPerDay;
    const std::uint64_t hours = afterDays / secondsPerHour;
    const std::uint64_t afterHours = afterDays % secondsPerHour;
    const std::uint64_t minutes = afterHours / secondsPerMinute;
    const std::uint64_t seconds = afterHours % secondsPerMinute;
    if (days > 0U) {
        return std::format("{} +{}d {}h", yearPart, days, hours);
    }
    if (hours > 0U || minutes > 0U) {
        return std::format("{} +{}h {:02}m", yearPart, hours, minutes);
    }
    if (seconds > 0U || time.elapsedSeconds.fractionalNumerator > 0U) {
        const double subMinuteSeconds =
            static_cast<double>(seconds) + static_cast<double>(time.elapsedSeconds.fractionalNumerator) /
                                               static_cast<double>(time.elapsedSeconds.fractionalDenominator);
        return std::format("{} +{}s", yearPart, formatTrimmedDecimal(subMinuteSeconds));
    }
    return std::format("{} +0h 00m", yearPart);
}

std::expected<std::uint64_t, std::string> readWholeNumber(std::string_view text, std::string_view name) {
    std::uint64_t value = 0U;
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), value);
    if (parsed.ec == std::errc::result_out_of_range) {
        return std::unexpected(std::format("{} cannot exceed 18446744073709551615.", name));
    }
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size()) {
        return std::unexpected(std::format("{} must be a whole number using digits 0–9.", name));
    }
    return value;
}

std::expected<double, std::string> readDepth(std::string_view text) {
    double depth = 0.0;
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), depth);
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size() || !std::isfinite(depth) || depth < 0.0) {
        return std::unexpected("Enter a non-negative depth in meters.");
    }
    return depth;
}

std::string percentage(std::uint64_t step, std::uint64_t count) {
    if (count == 0U) {
        return "0%";
    }
    return std::format("{:.5f}%", 100.0 * static_cast<double>(step) / static_cast<double>(count));
}

std::expected<engine::planetRun::Configuration, std::string> readForm(Rml::ElementDocument& document) {
    const auto seed = readWholeNumber(field(document, "seed").GetValue(), "Seed");
    if (!seed) {
        return std::unexpected(seed.error());
    }
    const auto steps = readWholeNumber(field(document, "stepCount").GetValue(), "Total steps");
    if (!steps || !*steps) {
        return std::unexpected(steps ? "Choose at least one step." : steps.error());
    }
    const auto target = readWholeNumber(field(document, "targetStep").GetValue(), "Target step");
    if (!target || *target > *steps) {
        return std::unexpected(target ? std::format("Choose a target between 0 and {}.", *steps) : target.error());
    }
    const auto amplitudeText = field(document, "mixingAmplitude").GetValue();
    double amplitude = 0.0;
    const auto parsed = std::from_chars(amplitudeText.data(), amplitudeText.data() + amplitudeText.size(), amplitude);
    if (parsed.ec != std::errc{} || parsed.ptr != amplitudeText.data() + amplitudeText.size() ||
        !(amplitude >= 0.0 && amplitude <= 1.0)) {
        return std::unexpected("Enter a mixing amplitude between 0 and 1.");
    }
    engine::planetRun::Configuration configuration{};
    configuration.seed = *seed;
    configuration.surfaceRefinements = world::voronoiSphere::highDetailPlanetarySubdivisionLevel;
    configuration.stepCount = *steps;
    configuration.targetStep = *target;
    configuration.mixingAmplitude = amplitude;
    configuration.physicsStage = readFormPhysicsStage(document);
    return configuration;
}

void setFormPhysicsStage(Rml::ElementDocument& document, simulation::planetInitialization::PhysicsStage stage) {
    const std::uint8_t selectedIndex = static_cast<std::uint8_t>(stage);
    for (std::uint8_t stageIndex = simulation::planetInitialization::minimumPhysicsStageValue;
         stageIndex <= simulation::planetInitialization::maximumPhysicsStageValue; ++stageIndex) {
        element(document, std::format("physicsStage_{}", stageIndex)).SetClass("chosen", stageIndex == selectedIndex);
    }
    label(document, "physicsStageNote", std::string{simulation::planetInitialization::physicsStageDescription(stage)});
}

simulation::planetInitialization::PhysicsStage readFormPhysicsStage(Rml::ElementDocument& document) {
    for (std::uint8_t stageIndex = simulation::planetInitialization::minimumPhysicsStageValue;
         stageIndex <= simulation::planetInitialization::maximumPhysicsStageValue; ++stageIndex) {
        if (element(document, std::format("physicsStage_{}", stageIndex)).IsClassSet("chosen")) {
            return static_cast<simulation::planetInitialization::PhysicsStage>(stageIndex);
        }
    }
    return simulation::planetInitialization::PhysicsStage::FullImpacts;
}

void refreshForm(Rml::ElementDocument& document, bool replacing) {
    const auto configuration = readForm(document);
    label(document, "headline", replacing ? "Start a new planet" : "New planet");
    label(document, "horizon",
          ageLabel(
              engine::planetRun::ExactYears{static_cast<std::int64_t>(simulation::chronology::planetGenerationYears)}));
    if (!configuration) {
        label(document, "preview", "—");
        label(document, "stepDuration", "");
        label(document, "validation", configuration.error());
        element(document, "start").SetClass("inactive", true);
        return;
    }
    const auto targetAge = engine::planetRun::ageYears(configuration->targetStep, configuration->stepCount);
    const auto stepAge = engine::planetRun::ageYears(1U, configuration->stepCount);
    label(document, "preview", targetAge ? ageLabel(*targetAge) : "—");
    label(document, "stepDuration", stepAge ? std::format("{} / step", ageLabel(*stepAge)) : "");
    label(document, "validation", "");
    element(document, "start").SetClass("inactive", false);
    const std::string fill = percentage(configuration->targetStep, configuration->stepCount);
    element(document, "distance").SetProperty("width", fill);
    element(document, "tick").SetProperty("left", fill);
}

void openForm(Rml::ElementDocument& document, const engine::planetRun::Configuration& configuration, bool replacing) {
    field(document, "seed").SetValue(std::to_string(configuration.seed));
    field(document, "stepCount").SetValue(std::to_string(configuration.stepCount));
    field(document, "targetStep").SetValue(std::to_string(configuration.targetStep));
    field(document, "mixingAmplitude").SetValue(std::format("{:g}", configuration.mixingAmplitude));
    setFormPhysicsStage(document, configuration.physicsStage);
    show(document, "cancel", true);
    refreshForm(document, replacing);
}

void updateRunToButtonState(Rml::ElementDocument& document, const engine::planetRun::Status& status) {
    const bool available = status.snapshot != nullptr;
    const bool paused =
        status.phase == engine::planetRun::Phase::paused || status.phase == engine::planetRun::Phase::failed;
    const bool dayTime = available && status.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime;
    const std::uint64_t currentStep = available ? status.snapshot->sample->time.step : 0U;
    const std::uint64_t stepCount = status.configuration.stepCount;
    bool enabled = available && paused && !dayTime && currentStep < stepCount;
    if (enabled) {
        const auto target = readWholeNumber(field(document, "destination").GetValue(), "Target step");
        enabled = target.has_value() && *target > currentStep && *target <= stepCount;
    }
    element(document, "runTo").SetClass("inactive", !enabled);
}

void updateDepthButtonState(Rml::ElementDocument& document) {
    const auto depthText = field(document, "depth").GetValue();
    const bool valid = !depthText.empty() && readDepth(depthText).has_value();
    element(document, "applyDepth").SetClass("inactive", !valid);
}

} // namespace derivean::application::ui
