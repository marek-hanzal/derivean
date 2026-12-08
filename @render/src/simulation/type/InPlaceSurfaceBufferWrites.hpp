#pragma once

namespace derivean::render::simulation {

struct InPlaceSurfaceBufferWrites {
    bool surfaceCells = false;
    bool boundaryLedger = false;
    bool anchorInterior = false;
};

} // namespace derivean::render::simulation
