#include "segregation-inspector/fn/ApplySegregationComparison.hpp"

#include "radial-segregation/constant/ReferenceRadialSegregation.hpp"
#include "radial-segregation/schema/RadialSegregationState.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <cmath>
#include <cstdio>
#include <string>

namespace derivean::application::ui {

namespace {

using simulation::radialSegregation::RadialSegregationState;

void applyProfile(Rml::ElementDocument& document, const char* profileIdentifier, const RadialSegregationState& state) {
    auto* profile = document.GetElementById(profileIdentifier);
    if (profile == nullptr) {
        return;
    }
    std::string markup;
    const double shellCount = static_cast<double>(state.dispersedVolumeFractions.size());
    double leftPercent = 0.0;
    for (std::size_t shellIndex = 0; shellIndex < state.dispersedVolumeFractions.size(); ++shellIndex) {
        const double rightPercent = 100.0 * std::cbrt(static_cast<double>(shellIndex + 1U) / shellCount);
        const double currentPercent = 100.0 * state.dispersedVolumeFractions[shellIndex];
        const double initialPercent = 100.0 * state.initialDispersedVolumeFractions[shellIndex];
        char shellMarkup[320];
        std::snprintf(shellMarkup, sizeof(shellMarkup),
            "<div class='composition-current' style='left:%.6f%%;width:%.6f%%;height:%.6f%%'></div>"
            "<div class='composition-initial' style='left:%.6f%%;width:%.6f%%;bottom:%.6f%%'></div>",
            leftPercent, rightPercent - leftPercent, currentPercent,
            leftPercent, rightPercent - leftPercent, initialPercent);
        markup += shellMarkup;
        leftPercent = rightPercent;
    }
    profile->SetInnerRML(markup);
}

void applyReadings(Rml::ElementDocument& document, const char* radiusIdentifier, const char* heatIdentifier,
    const RadialSegregationState& state) {
    char formatted[96];
    std::snprintf(formatted, sizeof(formatted), "%.1f → %.1f km",
        state.initialMeanDispersedRadiusMeters / 1000.0, state.meanDispersedRadiusMeters / 1000.0);
    setDocumentElementText(document, radiusIdentifier, formatted);
    std::snprintf(formatted, sizeof(formatted), "%.4e J", state.dissipatedHeatJoules);
    setDocumentElementText(document, heatIdentifier, formatted);
}

} // namespace

void applySegregationComparison(
    Rml::ElementDocument& document, const RadialSegregationState& uniform, const RadialSegregationState& seeded
) {
    applyProfile(document, "uniform-composition-plot", uniform);
    applyProfile(document, "seeded-composition-plot", seeded);
    applyReadings(document, "uniform-mean-iron-radius", "uniform-settling-heat", uniform);
    applyReadings(document, "seeded-mean-iron-radius", "seeded-settling-heat", seeded);
    char formatted[96];
    std::snprintf(formatted, sizeof(formatted), "%llu",
        static_cast<unsigned long long>(simulation::radialSegregation::referenceCompositionSeed));
    setDocumentElementText(document, "composition-seed", formatted);
    std::snprintf(formatted, sizeof(formatted), "%.4e kg", uniform.dispersedMassKilograms);
    setDocumentElementText(document, "segregation-iron-mass", formatted);
    std::snprintf(formatted, sizeof(formatted), "%.4e kg", uniform.carrierMassKilograms);
    setDocumentElementText(document, "segregation-silicate-mass", formatted);
}

} // namespace derivean::application::ui
