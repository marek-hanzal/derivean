#include "free-surface-crack-feed-inspector/fn/PublishFreeSurfaceCrackFeed.hpp"

#include "free-surface-crack-feed/constant/FreeSurfaceCrackFeedFixture.hpp"
#include "free-surface-crack-feed/fn/EvaluateFreeSurfaceCrackFeed.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <algorithm>
#include <cstdio>

namespace derivean::application::ui {

void publishFreeSurfaceCrackFeed(Rml::ElementDocument& document,
    const std::optional<freeSurfaceThermalLoadTransfer::FreeSurfaceThermalLoadTransfer>& captured,
    double elapsedSeconds) {
    using namespace freeSurfaceCrackFeed;
    const char* status = "Waiting for first cut";
    char time[64] = "—";
    char aperture[64] = "—";
    char reach[64] = "—";
    char mass[64] = "—";
    if (captured && captured->fillTrial) {
        const double age = std::max(0.0, elapsedSeconds - captured->onset.elapsedSeconds);
        status = "Could not solve feed";
        if (const auto feed = evaluateFreeSurfaceCrackFeed(*captured->fillTrial, age)) {
            if (feed->clearInletApertureMeters <= 0.0) status = "Inlet frozen";
            else if (feed->reachedMeters >= slotLengthMeters) status = "Slot full";
            else if (feed->remainingFeedKilograms <= 0.0) status = "Feed spent";
            else status = "Feeding";
            std::snprintf(time, sizeof(time), "%.3f / %.3f s", age, feed->inletFreezeSeconds);
            std::snprintf(aperture, sizeof(aperture), "%.3f mm", feed->clearInletApertureMeters * 1000.0);
            std::snprintf(reach, sizeof(reach), "%.3f mm / %g m", feed->reachedMeters * 1000.0, slotLengthMeters);
            std::snprintf(mass, sizeof(mass), "%.3f / %.1f mg",
                feed->deliveredKilograms * 1.0e6, feed->remainingFeedKilograms * 1.0e6);
        }
    }
    setDocumentElementText(document, "crack-feed-status", status);
    setDocumentElementText(document, "crack-feed-time", time);
    setDocumentElementText(document, "crack-feed-aperture", aperture);
    setDocumentElementText(document, "crack-feed-reach", reach);
    setDocumentElementText(document, "crack-feed-mass", mass);
}

} // namespace derivean::application::ui
