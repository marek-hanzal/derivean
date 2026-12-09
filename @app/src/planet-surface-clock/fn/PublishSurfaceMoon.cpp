#include "ui/service/DiagnosticHud.hpp"

#include "lunar-hud/constant/LunarPhaseNames.hpp"
#include "lunar-observation/schema/LunarObservation.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <format>
#include <numbers>

namespace derivean::application::ui {

void DiagnosticHud::publishSurfaceMoon(const simulation::astronomy::LunarObservation& moon) {
    if (!document_) return;
    constexpr double radiansToDiameterDegrees = 360.0 / std::numbers::pi;
    setDocumentElementText(*document_, "surface-lunar-phase",
        std::format("{} · {:.0f}% lit", nameOfLunarPhase(moon.phase), 100.0 * moon.illuminatedFraction).c_str());
    setDocumentElementText(*document_, "surface-lunar-size",
        std::format("{:.2f}° · {:.0f} km", moon.angularRadiusRadians * radiansToDiameterDegrees, moon.distanceMeters / 1000.0).c_str());
}

} // namespace derivean::application::ui
