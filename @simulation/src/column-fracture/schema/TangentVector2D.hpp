#pragma once

namespace derivean::simulation::columnFracture {

// Interleaved 16-byte local tangent vector enabling single-cache-line 128-bit neighbor gathers (ARM64 ldp).
struct alignas(16) TangentVector2D {
    double east = 0.0;
    double north = 0.0;
};

} // namespace derivean::simulation::columnFracture
