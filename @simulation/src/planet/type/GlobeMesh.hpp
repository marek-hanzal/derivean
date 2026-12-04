#pragma once

#include "geometry/constant/Sphere.hpp"

#include <cstdint>
#include <vector>

namespace derivean::planet {

// Semantic display quality for planetary globe mesh generation (replaces grid.level branching).
enum class GlobeMeshQuality : uint8_t {
    Coarse,   // coarse overview mesh (direct tectonic vertices)
    Standard, // surface detail mesh aligned with CatchmentGrid (~55 km)
    High,     // highest available surface detail
};

// Ready-to-render 3D icosahedral mesh of the whole planet (for orbital/horizon view).
struct GlobeMeshData {
    std::vector<float> positions;    // 3 * N floats, ECEF unit positions on S^2
    std::vector<float> normals;      // 3 * N floats, smooth area-weighted surface normals (eliminates flat facets)
    std::vector<float> elevations;   // N floats, m above PlanetRadius
    std::vector<float> waterLevel;   // N floats, standing water head in m above PlanetRadius, or DryWaterLevel
    std::vector<float> crust;        // N floats, continental felsic thickness (m) for submerged shelf/craton overlay
    std::vector<float> meltShare;    // 0..1 exposed melt coverage at globe resolution
    std::vector<float> tectonics;    // 3 * N floats: compression, extension, dominant shear (% / Myr)
    std::vector<float> diagnostics;  // 4 * N floats: [slope m/m, TPI relief metres (<0 canyon/hole, >0 ridge), temp C, precip m/yr]
    std::vector<float> oceanFlow;    // 4 * N floats: [currentEast m/s, currentNorth m/s, seaIce 0..1, upwelling m/day]
    std::vector<float> colors;       // 3 * N sRGB floats from the sampled material
    std::vector<uint32_t> indices;   // 3 * T triangle indices
    double radius{geometry::PlanetRadius};
    double seaLevel{};
    double surfaceKelvin{};
};

} // namespace derivean::planet
