#include "mixture-inspector/fn/ApplyMixtureReadings.hpp"

#include "mixture-cooling/schema/MixtureCoolingState.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <array>
#include <cstdio>

namespace derivean::application::ui {

namespace {

void setHeatKilojoules(Rml::ElementDocument& document, const char* identifier, double heatJoules) {
    char formatted[48];
    std::snprintf(formatted, sizeof(formatted), "%.2f kJ", heatJoules / 1000.0);
    setDocumentElementText(document, identifier, formatted);
}

} // namespace

void applyMixtureReadings(Rml::ElementDocument& document, const simulation::mixtureCooling::MixtureCoolingState& state) {
    char formatted[48];
    std::snprintf(formatted, sizeof(formatted), "%.2f K", state.temperatureKelvin);
    setDocumentElementText(document, "mixture-temperature", formatted);
    setHeatKilojoules(document, "mixture-heat-removed", state.heatRemovedJoules);
    setHeatKilojoules(document, "mixture-sensible-heat", state.sensibleHeatRemovedJoules);
    setHeatKilojoules(document, "mixture-latent-heat", state.latentHeatReleasedJoules);
    setHeatKilojoules(document, "mixture-remaining-enthalpy", state.remainingEnthalpyJoules);

    constexpr std::array massIdentifiers{"mixture-iron-mass", "mixture-peridotite-mass"};
    constexpr std::array fractionIdentifiers{"mixture-iron-melt", "mixture-peridotite-melt"};
    constexpr std::array levelIdentifiers{"mixture-iron-melt-level", "mixture-peridotite-melt-level"};
    constexpr std::array latentIdentifiers{"mixture-iron-latent", "mixture-peridotite-latent"};
    for (std::size_t constituentIndex = 0; constituentIndex < massIdentifiers.size(); ++constituentIndex) {
        const auto& constituent = state.constituents[constituentIndex];
        std::snprintf(formatted, sizeof(formatted), "%.4f kg", constituent.massKilograms);
        setDocumentElementText(document, massIdentifiers[constituentIndex], formatted);
        std::snprintf(formatted, sizeof(formatted), "%.1f%%", 100.0 * constituent.meltFraction);
        setDocumentElementText(document, fractionIdentifiers[constituentIndex], formatted);
        if (auto* level = document.GetElementById(levelIdentifiers[constituentIndex])) {
            level->SetProperty("width", formatted);
        }
        setHeatKilojoules(document, latentIdentifiers[constituentIndex], constituent.latentHeatReleasedJoules);
    }
}

} // namespace derivean::application::ui
