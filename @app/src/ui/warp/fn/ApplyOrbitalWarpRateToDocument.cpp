#include "ui/warp/fn/ApplyOrbitalWarpRateToDocument.hpp"

#include "orbit/time/constant/DesktopWarpRatePresets.hpp"
#include "ui/binding/fn/SetDocumentElementActive.hpp"

#include <cmath>

namespace derivean::application::ui {

void applyOrbitalWarpRateToDocument(Rml::ElementDocument& document, double activeWarpRate) {
    // Highlight active orbital warp rate button without reflow jitter.
    for (const auto& binding : orbit::desktopWarpRatePresets) {
        const bool isActiveRate = (binding.rateSecondsPerRealSecond == 0.0)
            ? (activeWarpRate <= 1.0e-6)
            : (std::abs(activeWarpRate - binding.rateSecondsPerRealSecond) <=
               0.05 * binding.rateSecondsPerRealSecond);
        setDocumentElementActive(document, binding.elementIdentifier, isActiveRate);
    }
}

} // namespace derivean::application::ui
