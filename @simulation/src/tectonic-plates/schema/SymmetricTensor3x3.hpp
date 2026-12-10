#pragma once

namespace derivean::simulation::tectonicPlates {

// Symmetric 3x3 rotational resistance or inertia tensor stored by its six independent upper-triangular entries.
struct SymmetricTensor3x3 {
    double element00 = 0.0;
    double element01 = 0.0;
    double element02 = 0.0;
    double element11 = 0.0;
    double element12 = 0.0;
    double element22 = 0.0;
};

} // namespace derivean::simulation::tectonicPlates
