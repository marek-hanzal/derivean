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
    // Exact local Delaunay planetary patch parameters (#107):
    // x = triangleCount, y = planetRadiusMeters, z = referenceFluidDepthMeters, w = reserved.
    glm::vec4 planetPatchParameters{0.0f, 6371000.0f, 2000.0f, 0.0f};
    // Global sphere-anchored volcanic crust relief modes projected into post-shift anchor ENU (#108).
    std::array<glm::vec4, 8> crustReliefWaveVectorAndPhase{};
    glm::vec4 crustReliefAmplitudes03{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 crustReliefAmplitudes47{0.0f, 0.0f, 0.0f, 0.0f};
};

} // namespace derivean::render::simulation
