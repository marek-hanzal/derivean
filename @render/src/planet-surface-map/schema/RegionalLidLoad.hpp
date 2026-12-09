#pragma once

#include <cstddef>

namespace derivean::render::world {

struct RegionalLidLoad {
    std::size_t neighborRegion;
    double sharedSolidDepthMeters;
    double stressPascals;
    double elasticEnergyJoulesPerSquareMeter;
};

} // namespace derivean::render::world
