#pragma once

namespace derivean::engine::breaklineMeshlets {

// Symmetric 4x4 Garland and Heckbert (1997, section 4) fundamental error quadric matrix stored as ten unique
// double-precision coefficients relative to the tile reference center.
struct SymmetricQuadricMatrix {
    double element00 = 0.0;
    double element01 = 0.0;
    double element02 = 0.0;
    double element03 = 0.0;
    double element11 = 0.0;
    double element12 = 0.0;
    double element13 = 0.0;
    double element22 = 0.0;
    double element23 = 0.0;
    double element33 = 0.0;
};

} // namespace derivean::engine::breaklineMeshlets
