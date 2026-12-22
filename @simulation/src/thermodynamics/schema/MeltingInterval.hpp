#pragma once

namespace derivean::simulation::thermodynamics {

// Solidus/liquidus temperatures and Clapeyron pressure slopes for one component at a fixed pressure.
struct MeltingInterval {
    double solidusKelvin = 0.0;
    double liquidusKelvin = 0.0;
    double solidusPressureSlopeKelvinPerPascal = 0.0;
    double liquidusPressureSlopeKelvinPerPascal = 0.0;
};

} // namespace derivean::simulation::thermodynamics
