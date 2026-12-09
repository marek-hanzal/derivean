#include "ui/service/DiagnosticHud.hpp"

#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

namespace derivean::application::ui {

std::optional<double> DiagnosticHud::publishPostImpactCooling(double elapsedSeconds) {
    if (document_ == nullptr) {
        return std::nullopt;
    }
    using namespace simulation::postImpact;
    const auto cooling = evaluatePostImpactCooling(elapsedSeconds, coolingSamplesPerDoubling,
        bareSurfaceEmissivity, MantleConvection::Disabled);
    if (!cooling) {
        return std::nullopt;
    }
    const auto setReading = [&](const char* identifier, const char* format, double value) {
        setDocumentElementNumber(*document_, identifier, format, value);
    };
    setReading("post-impact-cooling-surface", "%.1f K", cooling->surfaceTemperatureKelvin);
    setReading("post-impact-cooling-one-meter", "%.1f K", cooling->oneMeterTemperatureKelvin);
    setReading("post-impact-cooling-ten-meters", "%.1f K", cooling->tenMetersTemperatureKelvin);
    setReading("post-impact-cooling-center", "%.1f K", cooling->centerTemperatureKelvin);
    setReading("post-impact-cooling-solid-depth", "%.2f m", cooling->solidSurfaceDepthMeters);
    setReading("post-impact-cooling-power", "%.4e W", cooling->radiatedPowerWatts);
    setReading("post-impact-cooling-emitted", "%.4e J", cooling->radiatedEnergyJoules);
    setReading("post-impact-cooling-loss", "%.4e J", cooling->storedEnergyLossJoules);
    if (cooling->radiatedEnergyJoules > 0.0) {
        setReading("post-impact-cooling-balance", "%+.2e", (cooling->radiatedEnergyJoules - cooling->storedEnergyLossJoules) /
            cooling->radiatedEnergyJoules);
    } else {
        setDocumentElementText(*document_, "post-impact-cooling-balance", "—");
    }
    return cooling->surfaceTemperatureKelvin;
}

} // namespace derivean::application::ui
