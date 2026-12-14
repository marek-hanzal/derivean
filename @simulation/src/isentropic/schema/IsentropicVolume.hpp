#pragma once

namespace derivean::simulation::thermodynamics {
struct IsentropicVolume {
    double pressurePascals;
    double internalEnergyJoules;
    double bulkModulusPascals;
};
} // namespace derivean::simulation::thermodynamics
