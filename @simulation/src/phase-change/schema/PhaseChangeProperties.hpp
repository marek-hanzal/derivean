#pragma once

namespace derivean::simulation::phaseChange {

struct PhaseChangeProperties {
    double solidusKelvin;
    double liquidusKelvin;
    double fusionEnthalpyJoulesPerKilogram;
};

} // namespace derivean::simulation::phaseChange
