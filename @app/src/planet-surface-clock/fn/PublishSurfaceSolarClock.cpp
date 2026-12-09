#include "ui/service/DiagnosticHud.hpp"

#include "astronomy/type/PlanetaryAstronomyState.hpp"
#include "geological-calendar/fn/ComputeGeologicalCalendarDate.hpp"
#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <array>
#include <format>

namespace derivean::application::ui {

void DiagnosticHud::publishSurfaceSolarClock(const simulation::time::SimulationClock& ageSinceImpact,
    double longitudeDegrees, const simulation::astronomy::PlanetaryAstronomyState& astronomy) {
    if (!document_) return;
    constexpr std::array monthNames{"Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
    const auto date = simulation::chronology::computeGeologicalCalendarDate(ageSinceImpact, astronomy.wrappedOrbitalLongitudeRadians);
    setDocumentElementText(*document_, "surface-geological-date",
        std::format("{} {} · Age {} yr", date.dayOfMonth, monthNames[date.month - 1], date.yearSinceImpact).c_str());
    const auto greenwich = simulation::astronomy::computeMeanSolarCalendar(astronomy.elapsedMeanSolarDays);
    const auto local = simulation::astronomy::computeMeanSolarCalendar(astronomy.elapsedMeanSolarDays, longitudeDegrees);
    const auto formatTime = [](int secondOfDay) {
        return std::format("{:02}:{:02}:{:02}", secondOfDay / 3600, secondOfDay / 60 % 60, secondOfDay % 60);
    };
    setDocumentElementText(*document_, "surface-solar-calendar",
        std::format("{} Greenwich", formatTime(greenwich.secondOfDay)).c_str());
    setDocumentElementText(*document_, "surface-local-solar-time",
        std::format("{} (day {})", formatTime(local.secondOfDay), local.dayNumber).c_str());
    setDocumentElementText(*document_, "surface-solar-day-length", std::format("{:.2f} h", astronomy.solarDaySeconds / 3600.0).c_str());
}

} // namespace derivean::application::ui
