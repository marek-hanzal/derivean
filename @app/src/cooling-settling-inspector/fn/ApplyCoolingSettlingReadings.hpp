#pragma once

namespace Rml {
class ElementDocument;
}

namespace derivean::simulation::coolingSettlingSphere {
struct CoupledSphereState;
}

namespace derivean::application::ui {

void applyCoolingSettlingReadings(Rml::ElementDocument& document,
    const simulation::coolingSettlingSphere::CoupledSphereState& state);

} // namespace derivean::application::ui
