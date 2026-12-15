#include "ui/planet/fn/PlanetForm.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "ui/planet/fn/Elements.hpp"
#include <array>
#include <charconv>
#include <cmath>
#include <format>

namespace derivean::application::ui {
namespace {
constexpr std::array resolutions{"coarse", "standard", "fine"};
}

std::string ageLabel(const engine::planetRun::ExactYears& years) {
    if (denominator(years) != 1) {
        const simulation::time::ExactSeconds seconds =
            years * static_cast<std::uint64_t>(simulation::chronology::secondsPerJulianYear);
        if (seconds < static_cast<std::uint64_t>(simulation::chronology::secondsPerJulianDay) &&
            denominator(seconds) == 1) {
            return numerator(seconds).str() + " s";
        }
        // Preview only. The exact Deep Time ratio has a 64-bit step count as its largest denominator.
        const double rounded = numerator(years).convert_to<double>() / denominator(years).convert_to<double>();
        return rounded < 0.001 ? std::format("≈ {:.3g} yr", rounded) : std::format("≈ {:.3f} yr", rounded);
    }
    auto digits = numerator(years).str();
    for (auto position = digits.size(); position > 3; position -= 3) {
        digits.insert(position - 3, 1, ' ');
    }
    return digits + " yr";
}

std::expected<std::uint64_t, std::string> readWholeNumber(std::string_view text, std::string_view name) {
    std::uint64_t value = 0;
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
    double depth = 0;
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), depth);
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size() || !std::isfinite(depth) || depth < 0) {
        return std::unexpected("Enter a non-negative depth in meters.");
    }
    return depth;
}

std::string percentage(std::uint64_t step, std::uint64_t count) {
    // Only the width of the bar is approximate. No displayed age or fraction goes back into the clock.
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
    const auto* amplitudeEnd = amplitudeText.data() + amplitudeText.size();
    double amplitude = 0;
    const auto parsed = std::from_chars(amplitudeText.data(), amplitudeEnd, amplitude);
    if (parsed.ec != std::errc{} || parsed.ptr != amplitudeEnd || !(amplitude >= 0 && amplitude <= 1)) {
        return std::unexpected("Enter a mixing amplitude from 0 to 1.");
    }
    for (unsigned index = 0; index < resolutions.size(); ++index) {
        if (element(document, resolutions[index]).IsClassSet("chosen")) {
            return engine::planetRun::Configuration{*seed, index, *steps, *target, amplitude};
        }
    }
    return std::unexpected("Choose a supported resolution.");
}

void chooseResolution(Rml::ElementDocument& document, unsigned refinement) {
    for (unsigned index = 0; index < resolutions.size(); ++index) {
        element(document, resolutions[index]).SetClass("chosen", index == refinement);
    }
}

void refreshForm(Rml::ElementDocument& document, bool replacing) {
    const auto configuration = readForm(document);
    const auto age = configuration.and_then([](const engine::planetRun::Configuration& input) {
        return engine::planetRun::ageYears(input.targetStep, input.stepCount);
    });
    const auto duration = configuration.and_then([](const engine::planetRun::Configuration& input) {
        return engine::planetRun::ageYears(1, input.stepCount);
    });
    label(document, "stepDuration", duration ? ageLabel(*duration) + " per step" : "—");
    label(document, "preview", age ? ageLabel(*age) : "—");
    element(document, "validation").SetClass("error", !age);
    label(document, "validation",
          !age                        ? age.error()
          : replacing                 ? "Creating a planet replaces the current run."
          : configuration->targetStep ? "The simulation will stop at the target step."
                                      : "The planet will open at step 0.");
    const auto completed = configuration ? percentage(configuration->targetStep, configuration->stepCount) : "0%";
    element(document, "distance").SetProperty("width", completed);
    element(document, "tick").SetProperty("left", completed);
    show(document, "tick", age.has_value());
    std::string marks;
    // At higher counts the ticks would overlap on the smallest desktop.
    if (configuration && configuration->stepCount <= 48) {
        for (std::uint64_t step = 1; step < configuration->stepCount; ++step) {
            if (step != configuration->targetStep) {
                marks += std::format("<div style='left: {}'></div>", percentage(step, configuration->stepCount));
            }
        }
    }
    markup(document, "boundaries", marks);
    element(document, "start").SetClass("inactive", !age);
}

void openForm(Rml::ElementDocument& document, const engine::planetRun::Configuration& configuration, bool replacing) {
    field(document, "seed").SetValue(std::to_string(configuration.seed));
    field(document, "stepCount").SetValue(std::to_string(configuration.stepCount));
    field(document, "targetStep").SetValue(std::to_string(configuration.targetStep));
    field(document, "mixingAmplitude").SetValue(std::format("{}", configuration.mixingAmplitude));
    chooseResolution(document, configuration.surfaceRefinements);
    label(document, "horizon", ageLabel(engine::planetRun::ageYears(1, 1).value()));
    label(document, "cancel", replacing ? "Cancel" : "Back");
    element(document, "setup").SetScrollTop(0);
    refreshForm(document, replacing);
}
} // namespace derivean::application::ui
