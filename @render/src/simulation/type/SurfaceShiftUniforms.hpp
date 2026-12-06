#pragma once

#include <array>
#include <glm/vec4.hpp>

namespace derivean::render::simulation {

struct SurfaceShiftUniforms {
    glm::ivec4 shiftColumnsEastPerDomain{0, 0, 0, 0};
    glm::ivec4 shiftColumnsNorthPerDomain{0, 0, 0, 0};
    glm::vec4 domainSpacingsMeters{0.125f, 1.0f, 8.0f, 64.0f};
    glm::vec4 domainReferenceDepthsMeters{4.0f, 16.0f, 64.0f, 256.0f};
    glm::vec4 preShiftRemainderEastMeters{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 preShiftRemainderNorthMeters{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 planetFallbackState{0.0f, 2250.0f, 83.0f, 0.0f};
    glm::vec4 planetFallbackThermodynamics{2583.3333f, 0.0f, 0.0f, 0.0f};
    glm::vec4 planetFallbackPrecision{0.0f, 0.0f, 0.0f, 0.0f}; // x = specificEnthalpyLow (#86)
    glm::vec4 postShiftRemainderEastMeters{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 postShiftRemainderNorthMeters{0.0f, 0.0f, 0.0f, 0.0f};
    // 3x3 continuous Delaunay planetary patch covering [-16384, 0, +16384]^2 m around the new anchor (#107):
    // x = surfaceElevationOffsetMeters, y = thermalColumnDepthMeters, z = hasSpatialPatchFlag (on slot 0), w = 0.
    std::array<glm::vec4, 9> planetPatchElevationAndThermalDepth{};
    // 48-bit (hi, lo) specific enthalpy equivalent Kelvin for each of the 9 spatial patch nodes (#107).
    std::array<glm::vec4, 9> planetPatchEnthalpyHighLow{};
};

} // namespace derivean::render::simulation
