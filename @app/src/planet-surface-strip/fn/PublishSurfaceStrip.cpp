#include "planet-surface-strip/fn/PublishSurfaceStrip.hpp"

#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {

void publishSurfaceStrip(Rml::ElementDocument& document, const SurfaceCoolingReadings& readings) {
    const auto& supports = readings.patch.centerStripSupports;
    if (!supports) {
        setDocumentElementText(document, "surface-strip-state",
            readings.centerConvection == simulation::postImpact::MantleConvection::Enabled ? "Center conduction only" : "Not solid");
        setDocumentElementText(document, "surface-strip-forces", "—");
        setDocumentElementText(document, "surface-strip-short-break", "—");
        setDocumentElementText(document, "surface-strip-long-break", "—");
        setDocumentElementText(document, "surface-strip-heat", "—");
        return;
    }

    const auto& shortFailure = supports->failureAgeSeconds[0];
    const auto& longFailure = supports->failureAgeSeconds[1];
    const auto& fall = readings.strip.fall;
    const char* state = "Two supports";
    if (fall) state = fall->landed ? "Landed" : "Falling";
    else if (shortFailure || longFailure) state = "One support";
    setDocumentElementText(document, "surface-strip-state", state);
    char forces[64];
    std::snprintf(forces, sizeof(forces), "%.2f / %.2f kN", supports->supportForceNewtons[0] * 1e-3,
        supports->supportForceNewtons[1] * 1e-3);
    setDocumentElementText(document, "surface-strip-forces", forces);
    constexpr double secondsPerDay = 86400.0;
    const auto showFailure = [&](const char* identifier, std::optional<double> age) {
        if (age) setDocumentElementNumber(document, identifier, "%.3f d", *age / secondsPerDay);
        else setDocumentElementText(document, identifier, "—");
    };
    showFailure("surface-strip-short-break", shortFailure);
    showFailure("surface-strip-long-break", longFailure);
    setDocumentElementNumber(document, "surface-strip-heat", "%.3f J", fall ? fall->impactHeatJoules : 0.0);
}

} // namespace derivean::application::ui
