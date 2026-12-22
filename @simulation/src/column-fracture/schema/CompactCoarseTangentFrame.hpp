#pragma once

namespace derivean::simulation::columnFracture {

// Interleaved single-precision tangent frame (24 B/cell vs 48 B/cell across two separate double arrays) for the
// strictly symmetric SPD rigid-plate coarse operator Z_f A_c^{-1} Z_f^T, halving DRAM traffic inside hot PCG loops.
struct CompactCoarseTangentFrame {
    float eastX = 0.0F;
    float eastY = 0.0F;
    float eastZ = 0.0F;
    float northX = 0.0F;
    float northY = 0.0F;
    float northZ = 0.0F;
};

} // namespace derivean::simulation::columnFracture
