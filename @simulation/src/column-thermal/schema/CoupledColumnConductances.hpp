#pragma once

namespace derivean::simulation::columnThermal {

// Effective surface and mantle-crust areal thermal conductances blended across solid conduction and turbulent magma
// convection boundary layers.
struct CoupledColumnConductances {
    double surfaceConductanceWattsPerSquareMeterKelvin = 0.0;
    double mantleCrustConductanceWattsPerSquareMeterKelvin = 0.0;
};

} // namespace derivean::simulation::columnThermal
