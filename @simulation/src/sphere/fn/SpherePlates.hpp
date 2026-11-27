#pragma once

#include "sphere/type/SpherePlanet.hpp"

#include <vector>

namespace derivean::sim {

class Workers;

// Projects continental thermal blanketing, cold slab cooling and lateral viscosity-gradient torque
// from the IcoGrid lithosphere back onto the spectral mantle grid (Wilson cycle + poloidal↔toroidal coupling).
void projectFeedbackToMantle(const SpherePlanet& planet,
                             std::vector<double>& blanketing,
                             std::vector<double>& slabCooling,
                             std::vector<double>& torque);

// Global elliptic block-Jacobi PCG viscoplastic thin-shell Stokes solver on S² (Killing-exact on curved sphere).
// Produces piecewise-rigid rotating tectonic plates and narrow yielded plate boundaries (ridges, trenches,
// transform faults) directly from mantle convection and Bercovici shear-weakening viscoplasticity.
void solveViscoplasticPlates(SpherePlanet& planet, Workers* workers = nullptr);

} // namespace derivean::sim
