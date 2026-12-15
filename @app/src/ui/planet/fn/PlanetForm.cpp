#include "ui/planet/fn/PlanetForm.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "ui/planet/fn/Elements.hpp"

#include <array>
#include <charconv>
#include <cmath>
#include <format>

namespace derivean::application::ui {
namespace {

constexpr std::array<const char*, 3> resolutionIds{"coarse", "standard", "fine"};
constexpr std::array<unsigned, 3> resolutionLevels{3U, 4U, 5U};

unsigned selectedResolutionLevel(Rml::ElementDocument& document) {
    for (std::size_t index = 0U; index < resolutionIds.size(); ++index) {
        if (element(document, resolutionIds[index]).IsClassSet("chosen")) {
            return resolutionLevels[index];
        }
    }
    return 4U;
}

std::string compactYearLabel(std::uint64_t wholeYears) {
    if (wholeYears >= 1'000'000U) {
        const std::uint64_t megaYears = wholeYears / 1'000'000U;
        const std::uint64_t remainderYears = wholeYears % 1'000'000U;
        if (remainderYears == 0U) {
            return std::format("{} Myr", megaYears);
        }
        return std::format("{}M+{}y", megaYears, remainderYears);
    }
    return std::format("{} yr", wholeYears);
}

} // namespace

std::string ageLabel(const engine::planetRun::ExactYears& years) {
    if (years.fractionalNumerator != 0U) {
        const double totalSeconds =
            years.toDouble() * static_cast<double>(simulation::chronology::secondsPerJulianYear);
        if (totalSeconds < static_cast<double>(simulation::chronology::secondsPerJulianDay)) {
            return std::format("{:.3g} s", totalSeconds);
        }
        const double rounded = years.toDouble();
        return rounded < 0.001 ? std::format("≈ {:.3g} yr", rounded) : std::format("≈ {:.3f} yr", rounded);
    }
    std::string digits = std::to_string(years.wholeSeconds);
    for (auto position = digits.size(); position > 3U; position -= 3U) {
        digits.insert(position - 3U, 1U, ' ');
    }
    return digits + " yr";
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

    const std::string yearPart = compactYearLabel(wholeYears);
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
        return std::format("{} +{:.2g}s", yearPart, subMinuteSeconds);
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
    configuration.surfaceRefinements = selectedResolutionLevel(document);
    configuration.stepCount = *steps;
    configuration.targetStep = *target;
    configuration.mixingAmplitude = amplitude;
    return configuration;
}

void chooseResolution(Rml::ElementDocument& document, unsigned level) {
    for (std::size_t index = 0U; index < resolutionIds.size(); ++index) {
        element(document, resolutionIds[index]).SetClass("chosen", resolutionLevels[index] == level);
    }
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
    chooseResolution(document, configuration.surfaceRefinements);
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
