#include "ui/service/DiagnosticHud.hpp"

#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "planet-calendar/fn/ReadPlanetCalendarDate.hpp"
#include "solar-calendar/fn/ComputeMeanSolarCalendar.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include "solar-orbit/fn/SolarIrradiance.hpp"

#include <array>
#include <format>
#include <numbers>

namespace derivean::application::ui {

void DiagnosticHud::publishSurfaceSolarClock(const simulation::time::SimulationClock& ageSinceOrigin,
                                             double longitudeDegrees,
                                             const simulation::astronomy::PlanetaryAstronomyState& astronomy) {
    if (!document_) {
        return;
    }
    constexpr std::array monthNames{"Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
    const auto date = simulation::chronology::readPlanetCalendarDate(ageSinceOrigin);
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
    using namespace simulation::astronomy;
    const auto& orbit = astronomy.solarOrbit;
    setDocumentElementText(*document_, "surface-orbit-source",
                           orbit.source == SolarOrbitElements::Source::La2004 ? "La2004" : "Fixed estimate");
    setDocumentElementText(*document_, "surface-orbit-eccentricity", std::format("{:.5f}", orbit.eccentricity).c_str());
    setDocumentElementText(*document_, "surface-axial-tilt",
                           std::format("{:.3f}°", orbit.axialObliquityRadians * 180.0 / std::numbers::pi).c_str());
    setDocumentElementText(*document_, "surface-sun-distance",
                           std::format("{:.5f} AU", astronomy.sunDistanceMeters / astronomicalUnitMeters).c_str());
    const auto irradiance =
        solarIrradianceAtDistance(astronomy.referenceSolarIrradianceWattsPerSquareMeter, astronomy.sunDistanceMeters);
    setDocumentElementText(*document_, "surface-sun-irradiance", std::format("{:.2f} W/m²", irradiance).c_str());
    setDocumentElementText(*document_, "surface-solar-day-length",
                           std::format("{:.2f} h", astronomy.solarDaySeconds / 3600.0).c_str());
}

} // namespace derivean::application::ui
