#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"

namespace derivean::simulation::gravity::affine {
using Corners = std::array<world::Vector3Double, 4>;

struct SourceGeometry {
    Corners cornersMeters{};
    Corners outwardNormals{};
    Corners basisGradientsPerMeter{};
    std::array<double, 4> twiceFaceAreasSquareMeters{};
    std::array<world::Vector3Double, 6> edgeTangents{};
    std::array<double, 6> edgeLengthsMeters{};
    double volumeCubicMeters{};
    double inverseVolumePerCubicMeter{};
    double orientation{};
    double meanSquaredRadiusSquareMeters{};
};
} // namespace derivean::simulation::gravity::affine
