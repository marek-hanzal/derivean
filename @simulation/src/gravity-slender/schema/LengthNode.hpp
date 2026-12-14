#pragma once

namespace derivean::simulation::gravity::slender {
// Fraction and Jacobian are affine functions of the other filament's length fraction.
struct LengthNode {
    double fraction;
    double slope;
    double weight;
    double weightSlope;
};
} // namespace derivean::simulation::gravity::slender
