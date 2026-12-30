#pragma once

namespace derivean::engine::surfaceExplorer::detail {

struct WarpedVoronoiPlateHit {
    double edgeDistanceMeters = 0.0;
    double plateThicknessBias = 0.0;
    double widthModulation = 0.0;
    double surfaceRoughness = 0.0;
};

} // namespace derivean::engine::surfaceExplorer::detail
