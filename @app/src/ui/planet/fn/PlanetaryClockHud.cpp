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
#include <iterator>
#include <limits>
#include <numbers>

namespace derivean::application::ui {
namespace {

constexpr std::array<const char*, 12> gregorianMonthNames{
    "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
};

constexpr double degreesPerRadian = 180.0 / std::numbers::pi;

void appendUtcOffsetLabel(std::string& destination, int utcOffsetHours) {
    if (utcOffsetHours == 0) {
        destination.append("UTC");
        return;
    }
    if (utcOffsetHours > 0) {
        std::format_to(std::back_inserter(destination), "UTC+{}", utcOffsetHours);
        return;
    }
    std::format_to(std::back_inserter(destination), "UTC{}", utcOffsetHours);
}

void appendClockHoursMinutes(std::string& destination, int secondOfDay) {
    const int clampedSeconds = std::clamp(secondOfDay, 0, 86399);
    std::format_to(std::back_inserter(destination), "{:02}:{:02}", clampedSeconds / 3600, (clampedSeconds % 3600) / 60);
}

void appendPlanetaryCalendarDate(std::string& destination, const simulation::chronology::PlanetCalendarDate& date) {
    const std::size_t monthIndex =
        (date.month >= 1U && date.month <= 12U) ? static_cast<std::size_t>(date.month - 1U) : 0U;
    const char* monthName = gregorianMonthNames[monthIndex];
    if (date.year >= 0 && date.year < 10000) {
        std::format_to(std::back_inserter(destination), "{:02} {} {:04}", date.dayOfMonth, monthName, date.year);
        return;
    }
    std::format_to(std::back_inserter(destination), "{:02} {} {}", date.dayOfMonth, monthName, date.year);
}

[[nodiscard]] std::string formatClockHoursMinutes(int secondOfDay) {
    std::string formatted;
    formatted.reserve(8U);
    appendClockHoursMinutes(formatted, secondOfDay);
    return formatted;
}

[[nodiscard]] std::string formatClockHoursMinutesSeconds(int secondOfDay) {
    const int clampedSeconds = std::clamp(secondOfDay, 0, 86399);
    return std::format("{:02}:{:02}:{:02}", clampedSeconds / 3600, (clampedSeconds % 3600) / 60, clampedSeconds % 60);
}

[[nodiscard]] std::int64_t computePlanetaryAgeWholeYears(
    const simulation::time::SimulationClock& confirmedClock) noexcept {
    const auto normalized = simulation::time::normalizeSimulationClock(confirmedClock);
    const double totalSeconds = std::max(0.0, normalized.epochSeconds + normalized.localSeconds);
    const double wholeYearsDouble =
        std::floor(totalSeconds / static_cast<double>(simulation::chronology::secondsPerJulianYear));
    constexpr double maximumExactYearsDouble = 9.0e18;
    return (std::isfinite(wholeYearsDouble) && wholeYearsDouble >= 0.0)
               ? static_cast<std::int64_t>(std::min(wholeYearsDouble, maximumExactYearsDouble))
               : 0LL;
}

[[nodiscard]] std::string formatPlanetaryAgeYearsFromClock(const simulation::time::SimulationClock& confirmedClock) {
    return ageLabel(engine::planetRun::ExactYears{computePlanetaryAgeWholeYears(confirmedClock)});
}

} // namespace

std::string formatUtcOffsetLabel(int utcOffsetHours) {
    std::string formatted;
    formatted.reserve(8U);
    appendUtcOffsetLabel(formatted, utcOffsetHours);
    return formatted;
}

std::string formatPlanetaryCalendarDate(const simulation::chronology::PlanetCalendarDate& date) {
    std::string formatted;
    formatted.reserve(16U);
    appendPlanetaryCalendarDate(formatted, date);
    return formatted;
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

void formatPlanetaryClockPillLabelIntoBuffer(const PlanetFrame& frame, std::string& bufferOut,
                                             bool* hasCachedWholeYearsInOut, std::int64_t* cachedWholeYearsInOut,
                                             std::string* cachedAgeLabelInOut) {
    bufferOut.clear();
    const simulation::time::SimulationClock confirmedClock = resolveEffectiveSimulationClock(frame);
    const double observerLongitudeDegrees = resolveClockObserverLongitudeDegrees(frame);
    if (const auto localCalendar =
            simulation::chronology::readLocalPlanetCalendarDate(confirmedClock, observerLongitudeDegrees);
        localCalendar.has_value()) {
        appendPlanetaryCalendarDate(bufferOut, localCalendar->localDate);
        bufferOut.append(" · ");
        appendClockHoursMinutes(bufferOut, localCalendar->localDate.secondOfDay);
        bufferOut.push_back(' ');
        appendUtcOffsetLabel(bufferOut, localCalendar->utcOffsetHours);
        return;
    }
    const auto astronomyState = simulation::astronomy::evaluatePlanetaryAstronomy(
        simulation::astronomy::makeInitialOrbitConfiguration(), confirmedClock);
    const int utcOffsetHours = simulation::chronology::computeUtcOffsetHoursFromLongitude(observerLongitudeDegrees);
    const double zoneMeridianLongitudeDegrees = static_cast<double>(utcOffsetHours) * 15.0;
    const auto solarReading = simulation::astronomy::computeMeanSolarCalendar(astronomyState.elapsedMeanSolarDays,
                                                                              zoneMeridianLongitudeDegrees);
    if (hasCachedWholeYearsInOut != nullptr && cachedWholeYearsInOut != nullptr && cachedAgeLabelInOut != nullptr) {
        const std::int64_t wholeYears = computePlanetaryAgeWholeYears(confirmedClock);
        if (!(*hasCachedWholeYearsInOut) || *cachedWholeYearsInOut != wholeYears) {
            *cachedAgeLabelInOut = ageLabel(engine::planetRun::ExactYears{wholeYears});
            *cachedWholeYearsInOut = wholeYears;
            *hasCachedWholeYearsInOut = true;
        }
        bufferOut.append(*cachedAgeLabelInOut);
    } else {
        bufferOut.append(formatPlanetaryAgeYearsFromClock(confirmedClock));
    }
    bufferOut.append(" · ");
    appendClockHoursMinutes(bufferOut, solarReading.secondOfDay);
    bufferOut.push_back(' ');
    appendUtcOffsetLabel(bufferOut, utcOffsetHours);
}

void updatePlanetaryClockPill(Rml::ElementDocument& document, const PlanetFrame& frame, bool visible) {
    const bool inThreeDimensionalSurface = frame.surface.active && !frame.surface.mapOverlayOpen;
    if (!frame.status.snapshot || !inThreeDimensionalSurface) {
        show(document, "planetaryClockBar", false);
        label(document, "planetaryClockPill", "");
        return;
    }
    const auto reading = evaluatePlanetaryClockHud(frame);
    label(document, "planetaryClockPill", reading.hudPillLabel);
    show(document, "planetaryClockBar", visible);
}

} // namespace derivean::application::ui
