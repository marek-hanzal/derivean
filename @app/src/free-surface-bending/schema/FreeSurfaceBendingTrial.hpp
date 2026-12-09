#pragma once

#include "free-surface-fracture/schema/FreeSurfaceFractureScreening.hpp"

#include <vector>

namespace derivean::application {

struct FreeSurfaceBendingTrial {
    enum class Status { Ready, WaitingForSkin, WaitingForLiquid, Loaded, Unloaded, Invalid };

    Status status = Status::Ready;
    std::vector<double> stiffnessOffsetsMeters;
    std::vector<double> upperBendingStressPascals;
    FreeSurfaceFractureScreening fractureScreening;
    double minimumSkinMeters = 0.0;
    double maximumSkinMeters = 0.0;
    double peakLoadPascals = 0.0;
    double peakDeflectionMeters = 0.0;
    double peakStiffnessOffsetMeters = 0.0;
    double bendingEnergyJoules = 0.0;
};

} // namespace derivean::application
