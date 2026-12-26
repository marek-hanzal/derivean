#include "ui/planet/fn/PlanetaryClockHud.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-calendar/fn/ReadLocalPlanetCalendarDate.hpp"
#include "planet-run/fn/AgeYears.hpp"
#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/PlanetForm.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <numbers>

namespace derivean::application::ui {
namespace {

constexpr std::array<const char*, 12> gregorianMonthNames{
    "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
};

constexpr double degreesPerRadian = 180.0 / std::numbers::pi;

[[nodiscard]] std::string formatClockHoursMinutes(int secondOfDay) {
    const int clampedSeconds = std::clamp(secondOfDay, 0, 86399);
    const int hour = clampedSeconds / 3600;
    const int minute = (clampedSeconds % 3600) / 60;
    return std::format("{:02}:{:02}", hour, minute);
}

[[nodiscard]] std::string formatClockHoursMinutesSeconds(int secondOfDay) {
    const int clampedSeconds = std::clamp(secondOfDay, 0, 86399);
    const int hour = clampedSeconds / 3600;
    const int minute = (clampedSeconds % 3600) / 60;
    const int second = clampedSeconds % 60;
    return std::format("{:02}:{:02}:{:02}", hour, minute, second);
}

[[nodiscard]] std::string formatPlanetaryAgeYearsFromClock(const simulation::time::SimulationClock& confirmedClock) {
    const auto normalized = simulation::time::normalizeSimulationClock(confirmedClock);
    const double totalSeconds = std::max(0.0, normalized.epochSeconds + normalized.localSeconds);
    const double wholeYearsDouble =
        std::floor(totalSeconds / static_cast<double>(simulation::chronology::secondsPerJulianYear));
    constexpr double maximumExactYearsDouble = 9.0e18;
    const std::int64_t wholeYears = (std::isfinite(wholeYearsDouble) && wholeYearsDouble >= 0.0)
                                        ? static_cast<std::int64_t>(std::min(wholeYearsDouble, maximumExactYearsDouble))
                                        : 0LL;
    return ageLabel(engine::planetRun::ExactYears{wholeYears});
}

} // namespace

std::string formatUtcOffsetLabel(int utcOffsetHours) {
    if (utcOffsetHours == 0) {
        return "UTC";
    }
    if (utcOffsetHours > 0) {
        return std::format("UTC+{}", utcOffsetHours);
    }
    return std::format("UTC{}", utcOffsetHours);
}

std::string formatPlanetaryCalendarDate(const simulation::chronology::PlanetCalendarDate& date) {
    const std::size_t monthIndex =
        (date.month >= 1U && date.month <= 12U) ? static_cast<std::size_t>(date.month - 1U) : 0U;
    const char* monthName = gregorianMonthNames[monthIndex];
    if (date.year >= 0 && date.year < 10000) {
        return std::format("{:02} {} {:04}", date.dayOfMonth, monthName, date.year);
    }
    return std::format("{:02} {} {}", date.dayOfMonth, monthName, date.year);
}

simulation::time::SimulationClock resolveEffectiveSimulationClock(const PlanetFrame& frame) noexcept {
    if (!frame.status.snapshot) {
        return simulation::time::SimulationClock{};
    }
    auto confirmedClock = frame.status.snapshot->sample->time.elapsedSeconds.toSimulationClock();
    if (frame.surface.active && frame.surface.localElapsedSeconds > 0.0) {
        confirmedClock = simulation::time::advanceSimulationClock(confirmedClock, frame.surface.localElapsedSeconds);
    }
    return confirmedClock;
}

double resolveClockObserverLongitudeDegrees(const PlanetFrame& frame) noexcept {
    if (frame.surface.active && !frame.surface.mapOverlayOpen && frame.status.snapshot) {
        const double radiusMeters = frame.status.snapshot->reference.meanSurfaceRadiusMeters;
        const auto direction = engine::surfaceExplorer::surfaceExplorerDirection(frame.surface.explorer, radiusMeters);
        const auto geographic =
            simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});
        return geographic.longitudeDegrees;
    }
    if (frame.selection.has_value()) {
        return frame.selection->longitudeDegrees;
    }
    if (frame.view.flatMap) {
        return frame.view.flatCenterLongitudeRadians * degreesPerRadian;
    }
    const auto normalizedOrientation = engine::camera::normalizeOrbitalOrientation(frame.view.orbitalOrientation);
    const auto orbitalBasis = engine::camera::computeOrbitalBasis(normalizedOrientation);
    const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(
        {orbitalBasis.backDirection.x, orbitalBasis.backDirection.y, orbitalBasis.backDirection.z});
    return geographic.longitudeDegrees;
}

PlanetaryClockHudReading buildPlanetaryClockReading(const simulation::time::SimulationClock& confirmedClock,
                                                    double observerLongitudeDegrees) {
    const auto astronomyState = simulation::astronomy::evaluatePlanetaryAstronomy(
        simulation::astronomy::makeInitialOrbitConfiguration(), confirmedClock);
    const std::string dayLengthLabel = std::format("{:.2f} h", astronomyState.solarDaySeconds / 3600.0);

    if (const auto localCalendar =
            simulation::chronology::readLocalPlanetCalendarDate(confirmedClock, observerLongitudeDegrees);
        localCalendar.has_value()) {
        const std::string dateLabel = formatPlanetaryCalendarDate(localCalendar->localDate);
        const std::string zoneLabel = formatUtcOffsetLabel(localCalendar->utcOffsetHours);
        const int secondOfDay = localCalendar->localDate.secondOfDay;
        return PlanetaryClockHudReading{
            .hudPillLabel = std::format("{} · {} {}", dateLabel, formatClockHoursMinutes(secondOfDay), zoneLabel),
            .inspectorLocalTimeLabel = std::format("{} {}", formatClockHoursMinutesSeconds(secondOfDay), zoneLabel),
            .inspectorCalendarLabel = dateLabel,
            .inspectorDayLengthLabel = dayLengthLabel,
            .utcOffsetHours = localCalendar->utcOffsetHours,
            .calendarActive = true,
        };
    }

    const int utcOffsetHours = simulation::chronology::computeUtcOffsetHoursFromLongitude(observerLongitudeDegrees);
    const double zoneMeridianLongitudeDegrees = static_cast<double>(utcOffsetHours) * 15.0;
    const auto solarReading = simulation::astronomy::computeMeanSolarCalendar(astronomyState.elapsedMeanSolarDays,
                                                                              zoneMeridianLongitudeDegrees);
    const std::string planetaryAgeLabel = formatPlanetaryAgeYearsFromClock(confirmedClock);
    const std::string zoneLabel = formatUtcOffsetLabel(utcOffsetHours);
    return PlanetaryClockHudReading{
        .hudPillLabel =
            std::format("{} · {} {}", planetaryAgeLabel, formatClockHoursMinutes(solarReading.secondOfDay), zoneLabel),
        .inspectorLocalTimeLabel =
            std::format("{} {}", formatClockHoursMinutesSeconds(solarReading.secondOfDay), zoneLabel),
        .inspectorCalendarLabel = {},
        .inspectorDayLengthLabel = dayLengthLabel,
        .utcOffsetHours = utcOffsetHours,
        .calendarActive = false,
    };
}

PlanetaryClockHudReading evaluatePlanetaryClockHud(const PlanetFrame& frame) {
    return buildPlanetaryClockReading(resolveEffectiveSimulationClock(frame),
                                      resolveClockObserverLongitudeDegrees(frame));
}

void updatePlanetaryClockPill(Rml::ElementDocument& document, const PlanetFrame& frame, bool visible) {
    const bool inThreeDimensionalSurface = frame.surface.active && !frame.surface.mapOverlayOpen;
    if (!frame.status.snapshot || !inThreeDimensionalSurface) {
        show(document, "planetaryClockBar", false);
        label(document, "planetaryClockPill", "");
        return;
    }
    if (!visible) {
        show(document, "planetaryClockBar", false);
        return;
    }
    const auto reading = evaluatePlanetaryClockHud(frame);
    label(document, "planetaryClockPill", reading.hudPillLabel);
    show(document, "planetaryClockBar", true);
}

} // namespace derivean::application::ui
