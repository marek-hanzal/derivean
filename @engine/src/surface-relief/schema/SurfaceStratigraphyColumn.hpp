#pragma once

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

inline constexpr std::uint32_t surfaceStratigraphyLayerCount = 4U;
inline constexpr std::uint32_t maximumOpticalSpeciesKey = 32U;

// Dense lookup table of linear-RGB optical matte diffuse reflectance albedos loaded from MaterialEquationOfState
// (USGS Spectral Library Version 7; Kokaly et al. 2017, see docs/credits.md).
struct SpeciesOpticalLookup {
    std::array<glm::vec3, maximumOpticalSpeciesKey> matteAlbedosLinearRgb{};
    std::array<float, maximumOpticalSpeciesKey> mechanicalCompetence{};
    std::array<bool, maximumOpticalSpeciesKey> validSpecies{};
    glm::vec3 fallbackMatteAlbedoRgb{0.14f, 0.125f, 0.105f};
    float fallbackMechanicalCompetence = 0.75f;
};

// Compact per-cell 4-layer geological stratigraphy ordered top-down:
// [0] = Surface Cap, [1] = Upper Crust, [2] = Lower Crust, [3] = Basement.
struct CellStratigraphySummary {
    std::array<float, 3U> upperLayerThicknessesMeters{};
    std::array<float, surfaceStratigraphyLayerCount> layerCompetence{};
    std::array<glm::vec3, surfaceStratigraphyLayerCount> layerMatteAlbedosRgb{};
};

// Interpolated continuous 4-band geological column at a surface query point for roof and vertical cliff wall exposure.
struct StratigraphicColumnSample {
    float horizonElevationMeters = 0.0f;
    // Physical contact elevations (descending): [0] base of Surface Cap, [1] base of Upper Crust, [2] base of Lower
    // Crust.
    std::array<float, 3U> contactElevationsMeters{};
    std::array<glm::vec3, surfaceStratigraphyLayerCount> bandMatteAlbedosRgb{};
    bool valid = false;
};

} // namespace derivean::engine::surfaceExplorer
