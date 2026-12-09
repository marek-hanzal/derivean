#include "free-surface-inspector/fn/PublishStripProfile.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <algorithm>
#include <cstdio>

namespace derivean::application::ui {

void publishStripProfile(Rml::ElementDocument& document, const char* profileIdentifier,
    std::span<const double> samples, double halfScale, std::size_t edgePaddingCells) {
    auto* profile = document.GetElementById(profileIdentifier);
    if (!profile) return;
    Rml::String markup;
    Rml::String padding;
    for (std::size_t cell = 0; cell < edgePaddingCells; ++cell) padding += "<div class=\"profile-cell\"/>";
    markup += padding;
    for (double sample : samples) {
        const double verticalPercent = halfScale > 0.0 ? 50.0 - 50.0 * sample / halfScale : 50.0;
        char column[140];
        std::snprintf(column, sizeof(column),
            "<div class=\"profile-cell\"><div class=\"profile-level\" style=\"top:%.4f%%\"/></div>",
            std::clamp(verticalPercent, 1.0, 99.0));
        markup += column;
    }
    markup += padding;
    profile->SetInnerRML(markup);
}

} // namespace derivean::application::ui
