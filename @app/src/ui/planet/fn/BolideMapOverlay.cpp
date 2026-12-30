#include "ui/planet/fn/BolideMapOverlay.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "planet-run/fn/EvaluateSurfaceLandingAvailability.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/ClassifyBolideMeteorite.hpp"
#include "ui/planet/fn/Elements.hpp"

#include <RmlUi/Core/StringUtilities.h>
#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>

namespace derivean::application::ui {
namespace {

using namespace engine::surfaceBolides;

[[nodiscard]] double quantizeHalfStep(double value) noexcept {
    return std::round(value * 2.0) * 0.5;
}

[[nodiscard]] std::string formatCompactCoordinates(double latitudeDegrees, double longitudeDegrees) {
    return std::format("{:.1f}°{} {:.1f}°{}", std::abs(latitudeDegrees), latitudeDegrees >= 0.0 ? "N" : "S",
                       std::abs(longitudeDegrees), longitudeDegrees >= 0.0 ? "E" : "W");
}

[[nodiscard]] std::string formatImpactorMass(double massKilograms) {
    if (massKilograms >= 1.0e6) {
        return std::format("{:.1f} kt", massKilograms * 1.0e-6);
    }
    if (massKilograms >= 1.0e3) {
        return std::format("{:.1f} t", massKilograms * 1.0e-3);
    }
    return std::format("{:.0f} kg", massKilograms);
}

[[nodiscard]] std::string formatDiameterMeters(double diameterMeters) {
    if (diameterMeters >= 100.0) {
        return std::format("{:.0f} m", diameterMeters);
    }
    return std::format("{:.1f} m", diameterMeters);
}

[[nodiscard]] double impactAngleDegrees(const UpcomingBolideForecast& forecast) noexcept {
    return forecast.impactAngleRadians * (180.0 / std::numbers::pi);
}

[[nodiscard]] bool isGrazingBolideAngle(const UpcomingBolideForecast& forecast) noexcept {
    return impactAngleDegrees(forecast) < 15.0;
}

} // namespace

std::string formatBolideCountdownLabel(double leadTimeSeconds, bool includeTenths) {
    const double clampedSeconds = std::max(0.0, leadTimeSeconds);
    if (clampedSeconds < 60.0) {
        return includeTenths ? std::format("T-{:.1f}s", clampedSeconds)
                             : std::format("T-{:.0f}s", std::ceil(clampedSeconds));
    }
    const auto totalWholeSeconds = static_cast<std::uint64_t>(std::llround(clampedSeconds));
    if (totalWholeSeconds < 3600U) {
        const std::uint64_t minutes = totalWholeSeconds / 60U;
        const std::uint64_t seconds = totalWholeSeconds % 60U;
        return std::format("T-{:02}m{:02}s", minutes, seconds);
    }
    if (totalWholeSeconds < 86'400U) {
        const std::uint64_t hours = totalWholeSeconds / 3600U;
        const std::uint64_t minutes = (totalWholeSeconds % 3600U) / 60U;
        return std::format("T-{:02}h{:02}m", hours, minutes);
    }
    const std::uint64_t days = totalWholeSeconds / 86'400U;
    const std::uint64_t hours = (totalWholeSeconds % 86'400U) / 3600U;
    return std::format("T-{}d {:02}h", days, hours);
}

std::string formatInboundBolideHudSummary(const ActiveInboundBolideWarning& warning) {
    const auto& forecast = warning.forecast;
    const double angleDegrees = impactAngleDegrees(forecast);
    const BolideMeteoriteProfile meteoriteProfile =
        describeBolideMeteoriteProfile(resolveEffectiveBolideMeteoriteClass(forecast));
    const char* grazingSuffix = isGrazingBolideAngle(forecast) ? " (Grazing)" : "";
    return std::format("Bolide {} · {} {} · {:.1f} km/s @ {:.0f}°{}",
                       formatBolideCountdownLabel(warning.remainingSeconds, true),
                       formatDiameterMeters(forecast.projectileDiameterMeters), meteoriteProfile.shortLabel,
                       forecast.impactSpeedMetersPerSecond * 1.0e-3, angleDegrees, grazingSuffix);
}

void renderIncomingBolideMarkerLayer(Rml::ElementDocument& document, const UpcomingBolideForecast* forecast,
                                     const ProjectedBolideMapMarker* projectedMarker,
                                     const ExactBolideTimestamp& currentTimestamp, double stageWidthLogical,
                                     double stageHeightLogical, bool popoverOpen, bool visible) {
    const bool showMarker = visible && forecast != nullptr && projectedMarker != nullptr;
    show(document, "bolideOverlayLayer", showMarker);
    if (!showMarker) {
        markup(document, "bolideOverlayLayer", "");
        return;
    }

    const double leadTimeSeconds =
        std::max(0.0, bolideTimestampDifferenceSeconds(forecast->impactTimestamp, currentTimestamp));
    const double angleDegrees = impactAngleDegrees(*forecast);
    const BolideMeteoriteProfile meteoriteProfile =
        describeBolideMeteoriteProfile(resolveEffectiveBolideMeteoriteClass(*forecast));
    const char* grazingSuffix = isGrazingBolideAngle(*forecast) ? " (Grazing)" : "";
    const std::string labelText = std::format(
        "Bolide · {} {} · {} · {:.0f} km/s @ {:.0f}°{}", formatDiameterMeters(forecast->projectileDiameterMeters),
        meteoriteProfile.shortLabel, formatBolideCountdownLabel(leadTimeSeconds, false),
        forecast->impactSpeedMetersPerSecond * 1.0e-3, angleDegrees, grazingSuffix);

    const double pinHorizontalPixels = quantizeHalfStep(projectedMarker->screenHorizontalPixels);
    const double pinVerticalPixels = quantizeHalfStep(projectedMarker->screenVerticalPixels);
    const double estimatedLabelWidth = std::min(340.0, static_cast<double>(labelText.size()) * 6.8 + 18.0);
    double labelLeft = pinHorizontalPixels + 16.0;
    if (labelLeft + estimatedLabelWidth > stageWidthLogical - 12.0) {
        labelLeft = pinHorizontalPixels - 16.0 - estimatedLabelWidth;
    }
    labelLeft = std::clamp(labelLeft, 12.0, std::max(12.0, stageWidthLogical - estimatedLabelWidth - 12.0));
    const double labelTop = std::clamp(pinVerticalPixels - 11.0, 42.0, std::max(42.0, stageHeightLogical - 28.0));

    const std::string content =
        std::format("<button id='incomingBolidePin' class='bolidePin{}' style='left:{:.1f}dp;top:{:.1f}dp;'>!</button>"
                    "<div class='bolideLabel' style='left:{:.1f}dp;top:{:.1f}dp;'>{}</div>",
                    popoverOpen ? " chosen" : "", pinHorizontalPixels, pinVerticalPixels, quantizeHalfStep(labelLeft),
                    quantizeHalfStep(labelTop), Rml::StringUtilities::EncodeRml(labelText));
    markup(document, "bolideOverlayLayer", content);
}

void renderIncomingBolidePopover(Rml::ElementDocument& document, const UpcomingBolideForecast* forecast,
                                 const ProjectedBolideMapMarker* projectedMarker,
                                 const ExactBolideTimestamp& currentTimestamp, double stageWidthLogical,
                                 double stageHeightLogical, bool surfaceActive,
                                 const engine::planetRun::SurfaceLandingAvailability& surfaceLanding, bool visible) {
    const bool showPopover = visible && forecast != nullptr && projectedMarker != nullptr;
    if (!showPopover) {
        show(document, "bolidePopover", false);
        markup(document, "bolidePopoverBody", "");
        return;
    }

    const double leadTimeSeconds =
        std::max(0.0, bolideTimestampDifferenceSeconds(forecast->impactTimestamp, currentTimestamp));
    const double angleDegrees = impactAngleDegrees(*forecast);
    const bool grazing = isGrazingBolideAngle(*forecast);
    const BolideMeteoriteProfile meteoriteProfile =
        describeBolideMeteoriteProfile(resolveEffectiveBolideMeteoriteClass(*forecast));
    const char* compositionName = meteoriteProfile.displayName;
    const char* craterGeometryTag = grazing ? " · Elliptical" : "";
    const std::string coordinatesText = formatCompactCoordinates(forecast->latitudeDegrees, forecast->longitudeDegrees);
    const std::string countdownText = formatBolideCountdownLabel(leadTimeSeconds, leadTimeSeconds < 60.0);
    const bool landingLocked = !surfaceActive && !surfaceLanding.unlocked;
    const std::string watchButtonLabel =
        landingLocked
            ? std::format("3D lookout unlocks at 4.568 Gyr ({})",
                          engine::planetRun::formatSurfaceLandingProgressLabel(surfaceLanding))
            : (leadTimeSeconds > localBolideWatchLeadTimeSeconds ? "Watch Impact (T-30s)"
                                                                 : std::format("Watch Impact ({})", countdownText));
    const char* watchButtonClass = landingLocked ? "bolideWatchButton inactive" : "primary bolideWatchButton";
    const bool brakedFall = !forecast->airburstOccurred &&
                            ((forecast->atmosphericEntryEvaluated &&
                              forecast->surfaceImpactSpeedMetersPerSecond <
                                  simulation::crustalImpacts::minimumCrateringSurfaceSpeedMetersPerSecond) ||
                             (forecast->hitsSolidCrust && !(forecast->predictedCrater.rimRadiusMeters > 0.0f)));
    const char* outcomeCaption = forecast->airburstOccurred
                                     ? "Airburst"
                                     : (brakedFall ? "Meteorite" : (forecast->hitsSolidCrust ? "Crater" : "Splash"));
    const std::string outcomeValue =
        forecast->airburstOccurred
            ? (forecast->airburstAltitudeMeters >= 1000.0
                   ? std::format("Alt {:.1f} km · No crater", forecast->airburstAltitudeMeters * 1.0e-3)
                   : std::format("Alt {:.0f} m · No crater", forecast->airburstAltitudeMeters))
            : (brakedFall ? std::format("Braked {:.0f} m/s · No crater", forecast->surfaceImpactSpeedMetersPerSecond)
                          : (!forecast->hitsSolidCrust
                                 ? std::string("Molten surface · No crater")
                                 : std::format("R {:.1f} m · D {:.1f} m{}", forecast->predictedCrater.rimRadiusMeters,
                                               forecast->predictedCrater.excavationDepthMeters, craterGeometryTag)));

    const std::string bodyMarkup = std::format(
        "<div class='bolideTelemetryRow'><div class='caption'>Target</div>"
        "<div class='number'>{}</div></div>"
        "<div class='bolideTelemetryRow'><div class='caption'>Impact in</div>"
        "<div class='number warm'>{}</div></div>"
        "<div class='bolideTelemetryRow'><div class='caption'>Body</div>"
        "<div class='number'>{} · {}</div></div>"
        "<div class='bolideTelemetryRow'><div class='caption'>Composition</div>"
        "<div class='number'>{}</div></div>"
        "<div class='bolideTelemetryRow'><div class='caption'>Trajectory</div>"
        "<div class='number'>{:.1f} km/s @ {:.0f}°{}</div></div>"
        "<div class='bolideTelemetryRow'><div class='caption'>{}</div>"
        "<div class='number'>{}</div></div>"
        "<button id='watchBolideImpact' class='{}'>{}</button>",
        Rml::StringUtilities::EncodeRml(coordinatesText), Rml::StringUtilities::EncodeRml(countdownText),
        Rml::StringUtilities::EncodeRml(formatDiameterMeters(forecast->projectileDiameterMeters)),
        Rml::StringUtilities::EncodeRml(formatImpactorMass(forecast->projectileMassKilograms)),
        Rml::StringUtilities::EncodeRml(compositionName), forecast->impactSpeedMetersPerSecond * 1.0e-3, angleDegrees,
        grazing ? " (Grazing)" : "", outcomeCaption, Rml::StringUtilities::EncodeRml(outcomeValue), watchButtonClass,
        Rml::StringUtilities::EncodeRml(watchButtonLabel));
    markup(document, "bolidePopoverBody", bodyMarkup);

    const double popoverWidth = stageWidthLogical < 768.0 ? 240.0 : 292.0;
    constexpr double estimatedHeight = 232.0;
    double popoverLeft = projectedMarker->screenHorizontalPixels + 22.0;
    if (popoverLeft + popoverWidth > stageWidthLogical - 12.0) {
        popoverLeft = projectedMarker->screenHorizontalPixels - 22.0 - popoverWidth;
    }
    popoverLeft = std::clamp(popoverLeft, 12.0, std::max(12.0, stageWidthLogical - popoverWidth - 12.0));
    const double popoverTop = std::clamp(projectedMarker->screenVerticalPixels - 36.0, 44.0,
                                         std::max(44.0, stageHeightLogical - estimatedHeight - 12.0));

    auto& popover = element(document, "bolidePopover");
    popover.SetProperty("left", std::format("{:.1f}dp", quantizeHalfStep(popoverLeft)));
    popover.SetProperty("top", std::format("{:.1f}dp", quantizeHalfStep(popoverTop)));
    show(document, "bolidePopover", true);
}

} // namespace derivean::application::ui
