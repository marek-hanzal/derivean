#include "elastic-sample-inspector/fn/SetElasticShearDrawing.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::ui {

bool setElasticShearDrawing(Rml::ElementDocument& document, Rml::Element& specimen, double strainRelativeToReference) {
    auto* upperPlaten = document.GetElementById("sample-upper-platen");
    if (upperPlaten == nullptr) {
        return false;
    }

    // At the reference load the exaggerated deflection occupies 12% of the unloaded drawing height.
    constexpr double referenceDrawingDisplacementFraction = 0.12;
    const double angleDegrees = std::atan(referenceDrawingDisplacementFraction * strainRelativeToReference) *
        180.0 / std::numbers::pi;
    char specimenTransform[32];
    char platenTransform[32];
    // The sample skews around the fixed bottom. The inverse skew keeps the sliding top platen rigid.
    std::snprintf(specimenTransform, sizeof(specimenTransform), "skewX(%.7fdeg)", -angleDegrees);
    std::snprintf(platenTransform, sizeof(platenTransform), "skewX(%.7fdeg)", angleDegrees);
    return specimen.SetProperty("transform", specimenTransform) && upperPlaten->SetProperty("transform", platenTransform);
}

} // namespace derivean::application::ui
