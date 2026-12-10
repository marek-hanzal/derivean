#include "ui/service/DiagnosticHud.hpp"

#include "eclipse-hud/constant/EclipseNames.hpp"
#include "planet-surface-astronomy/schema/SurfaceSkyObservation.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <format>

namespace derivean::application::ui {

void DiagnosticHud::publishSurfaceEclipse(const SurfaceSkyObservation& observation, bool observingFromSurface) {
    if (!document_) {
        return;
    }
    using namespace simulation::astronomy;
    const auto& solar = observation.solarEclipse;
    if (solar.kind != SolarDiscOccultationKind::None) {
        setDocumentElementText(*document_, "surface-eclipse",
                               std::format("{} solar eclipse · {:.1f}% covered{}", nameOfSolarEclipse(solar.kind),
                                           solar.obscuredSolarDiscFraction * 100.0,
                                           observingFromSurface ? " · E to look" : "")
                                   .c_str());
    } else if (observation.lunarEclipse != LunarEclipseKind::None) {
        setDocumentElementText(*document_, "surface-eclipse",
                               std::format("{} lunar eclipse{}", nameOfLunarEclipse(observation.lunarEclipse),
                                           !observation.moonAboveHorizon ? " · below horizon"
                                           : observingFromSurface        ? " · E to look"
                                                                         : "")
                                   .c_str());
    } else {
        setDocumentElementText(*document_, "surface-eclipse", "");
    }
}

} // namespace derivean::application::ui
