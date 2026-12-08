#pragma once

#include "simulation/surface/mesh/SampledColumnPoint.slang"

struct SurfaceMeshNeighborhood {
    SampledColumnPoint center;
    SampledColumnPoint east;
    SampledColumnPoint west;
    SampledColumnPoint north;
    SampledColumnPoint south;
    SampledColumnPoint southWest;
    SampledColumnPoint southEast;
    SampledColumnPoint northEast;
    SampledColumnPoint northWest;
};
