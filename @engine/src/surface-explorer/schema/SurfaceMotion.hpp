#pragma once

namespace derivean::engine::surfaceExplorer {

struct SurfaceMotion {
    double forward = 0.0;
    double lateral = 0.0;
    bool accelerated = false;
    bool jump = false;
};

} // namespace derivean::engine::surfaceExplorer
