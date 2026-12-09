#pragma once

namespace Rml {
class ElementDocument;
}

namespace derivean::simulation::radialSegregation {
struct RadialSegregationState;
}

namespace derivean::application::ui {

void applySegregationComparison(
    Rml::ElementDocument& document,
    const simulation::radialSegregation::RadialSegregationState& uniform,
    const simulation::radialSegregation::RadialSegregationState& seeded
);

} // namespace derivean::application::ui
