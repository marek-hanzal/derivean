#include "free-surface-inspector/fn/PublishStripProfile.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <algorithm>
#include <cstdio>

namespace derivean::application::ui {

void publishStripProfile(Rml::ElementDocument& document, const char* profileIdentifier,
    std::span<const double> offsets, double halfScaleMeters) {
    auto* profile = document.GetElementById(profileIdentifier);
    if (!profile) return;
    Rml::String markup;
    for (double offset : offsets) {
        const double verticalPercent = halfScaleMeters > 0.0 ? 50.0 - 50.0 * offset / halfScaleMeters : 50.0;
        char column[140];
        std::snprintf(column, sizeof(column),
            "<div class=\"profile-cell\"><div class=\"profile-level\" style=\"top:%.4f%%\"/></div>",
            std::clamp(verticalPercent, 1.0, 99.0));
        markup += column;
    }
    profile->SetInnerRML(markup);
}

} // namespace derivean::application::ui
