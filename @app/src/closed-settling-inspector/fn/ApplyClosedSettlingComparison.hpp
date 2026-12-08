#pragma once

namespace Rml {
class ElementDocument;
}

namespace derivean::simulation::settlingEnthalpy {
struct SettlingRegion;
}

namespace derivean::application::ui {

void applyClosedSettlingComparison(
    Rml::ElementDocument& document, const simulation::settlingEnthalpy::SettlingRegion& uniform,
    const simulation::settlingEnthalpy::SettlingRegion& seeded
);

} // namespace derivean::application::ui
