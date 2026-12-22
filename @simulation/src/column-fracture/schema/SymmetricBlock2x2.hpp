#pragma once

namespace derivean::simulation::columnFracture {

// Symmetric 2x2 tangent-plane block matrix in local (East, North) coordinates.
struct SymmetricBlock2x2 {
    double eastEast = 0.0;
    double eastNorth = 0.0;
    double northNorth = 0.0;
};

} // namespace derivean::simulation::columnFracture
