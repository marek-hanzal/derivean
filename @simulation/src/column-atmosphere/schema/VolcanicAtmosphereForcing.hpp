#pragma once

namespace derivean::simulation::columnAtmosphere {

// Magmatic emplacement and subduction-recycling mass totals driving volcanic volatile outgassing and oceanic carbonate
// recycling without coupling column-atmosphere to column-tectonics.
struct VolcanicAtmosphereForcing {
    double ridgeBasaltEmplacedKilograms = 0.0;
    double decompressionMeltEmplacedKilograms = 0.0;
    double arcFelsicProducedKilograms = 0.0;
    double subductedBasaltRecycledKilograms = 0.0;
};

} // namespace derivean::simulation::columnAtmosphere
