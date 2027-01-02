#pragma once

#include "planet-calendar/schema/PlanetCalendarDate.hpp"
#include "planet/schema/PlanetFrame.hpp"
#include "time/schema/SimulationClock.hpp"
#include "ui/schema/PlanetaryClockHudReading.hpp"

#include <string>

namespace Rml {
class ElementDocument;
} // namespace Rml

namespace derivean::application::ui {

[[nodiscard]] std::string formatUtcOffsetLabel(int utcOffsetHours);
[[nodiscard]] std::string formatPlanetaryCalendarDate(const simulation::chronology::PlanetCalendarDate& date);
[[nodiscard]] simulation::time::SimulationClock resolveEffectiveSimulationClock(const PlanetFrame& frame) noexcept;
[[nodiscard]] double resolveClockObserverLongitudeDegrees(const PlanetFrame& frame) noexcept;
[[nodiscard]] PlanetaryClockHudReading buildPlanetaryClockReading(
    const simulation::time::SimulationClock& confirmedClock, double observerLongitudeDegrees);
[[nodiscard]] PlanetaryClockHudReading evaluatePlanetaryClockHud(const PlanetFrame& frame);
// Formats only the compact HH:MM clock pill label directly into bufferOut with zero steady-state heap allocations.
void formatPlanetaryClockPillLabelIntoBuffer(const PlanetFrame& frame, std::string& bufferOut,
                                             bool* hasCachedWholeYearsInOut = nullptr,
                                             std::int64_t* cachedWholeYearsInOut = nullptr,
                                             std::string* cachedAgeLabelInOut = nullptr);
void updatePlanetaryClockPill(Rml::ElementDocument& document, const PlanetFrame& frame, bool visible);

} // namespace derivean::application::ui
