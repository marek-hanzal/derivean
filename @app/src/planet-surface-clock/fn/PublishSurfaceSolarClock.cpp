#include "ui/service/DiagnosticHud.hpp"

#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "planet-calendar/fn/ReadPlanetCalendarDate.hpp"
#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <array>
#include <format>

namespace derivean::application::ui {

void DiagnosticHud::publishSurfaceSolarClock(const simulation::time::SimulationClock& ageSinceImpact,
                                             double longitudeDegrees,
                                             const simulation::astronomy::PlanetaryAstronomyState& astronomy) {
    if (!document_) {
        return;
    }
    constexpr std::array monthNames{"Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
    const auto date = simulation::chronology::readPlanetCalendarDate(ageSinceImpact);
    const auto formatTime = [](int secondOfDay) {
        return std::format("{:02}:{:02}:{:02}", secondOfDay / 3600, secondOfDay / 60 % 60, secondOfDay % 60);
    };
    setDocumentElementText(
        *document_, "surface-geological-date",
        date ? std::format("{} {} {:04}", date->dayOfMonth, monthNames[date->month - 1], date->year).c_str() : "");
    setDocumentElementText(*document_, "surface-solar-calendar", date ? formatTime(date->secondOfDay).c_str() : "");
    setDocumentElementText(*document_, "surface-local-solar-time",
                           date ? formatTime(simulation::astronomy::computeMeanSolarCalendar(
                                                 astronomy.elapsedMeanSolarDays, longitudeDegrees)
                                                 .secondOfDay)
                                      .c_str()
                                : "");
    setDocumentElementText(*document_, "surface-solar-day-length",
                           std::format("{:.2f} h", astronomy.solarDaySeconds / 3600.0).c_str());
}

} // namespace derivean::application::ui
