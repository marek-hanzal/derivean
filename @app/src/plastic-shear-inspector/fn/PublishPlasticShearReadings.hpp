#pragma once

#include "elastoplastic-shear/schema/ElastoplasticShearReadings.hpp"
#include "elastoplastic-shear/schema/ElastoplasticShearState.hpp"

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

void publishPlasticShearReadings(Rml::ElementDocument& document,
    const simulation::elastoplasticShear::ElastoplasticShearReadings& readings,
    const simulation::elastoplasticShear::ElastoplasticShearState& state);

} // namespace derivean::application::ui
