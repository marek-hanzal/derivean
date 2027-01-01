#pragma once

#include <glm/vec4.hpp>

namespace derivean::terrain::sparseSdf {

// Matches Slang GpuGeologicalStackRecipe (240 bytes, 15 x float4).
struct alignas(16) GpuGeologicalStackRecipe {
    glm::vec4 pass1TiltAndFold{0.0f};
    glm::vec4 pass1FaultAndStrain{0.0f};
    glm::vec4 pass1UpliftAndMacroWarp{0.0f};
    glm::vec4 pass1WarpMesoMicro{0.0f};
    glm::vec4 pass1Anisotropy{0.0f};
    glm::vec4 pass2Horizons{0.0f};
    glm::vec4 pass2And3Carving{0.0f};
    glm::vec4 pass3OverhangAndArch{0.0f};
    glm::vec4 pass3ArchAndPrecipitate{0.0f};
    glm::vec4 pass4FracturePrimary{0.0f};
    glm::vec4 pass4And5Talus{0.0f};
    glm::vec4 pass5Soil{0.0f};
    glm::vec4 pass5Cryosphere{0.0f};
    glm::vec4 pass4ColumnarCooling{0.0f};
    glm::vec4 pass4FacetedAndMegablocks{0.0f};
};

static_assert(sizeof(GpuGeologicalStackRecipe) == 240U && alignof(GpuGeologicalStackRecipe) == 16U);

} // namespace derivean::terrain::sparseSdf
