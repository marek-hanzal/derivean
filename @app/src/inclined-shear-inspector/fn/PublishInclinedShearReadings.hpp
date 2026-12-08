#pragma once

#include "elastoplastic-shear/schema/ElastoplasticShearReadings.hpp"
#include "inclined-shear-release/schema/InclinedShearResponse.hpp"

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

void publishInclinedShearReadings(Rml::ElementDocument& document,
    const simulation::inclinedShearRelease::InclinedShearResponse& response,
    const simulation::elastoplasticShear::ElastoplasticShearReadings& layer);

} // namespace derivean::application::ui
