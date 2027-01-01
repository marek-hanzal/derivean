#pragma once

#include "surface-relief/constant/SurfaceMatterOpticalTable.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::catalog {

struct CatalogMatterOpticalDefaults {
    glm::vec3 primaryLinearAlbedoRgb{0.240f, 0.255f, 0.275f};
    float primaryRoughness = 0.78f;
    float metallic = 0.0f;
};

// Delegates 1:1 to the canonical 28-row engine surface matter optical table (0..27, zero clamping to 12).
[[nodiscard]] inline CatalogMatterOpticalDefaults lookupCatalogMatterOpticalDefaults(
    std::uint32_t matterClass) noexcept {
    const engine::surfaceExplorer::SurfaceMatterOpticalPropertyRow& row =
        engine::surfaceExplorer::lookupSurfaceMatterOpticalPropertyRow(matterClass);
    return CatalogMatterOpticalDefaults{
        .primaryLinearAlbedoRgb = row.primaryLinearAlbedoRgb,
        .primaryRoughness = row.primaryRoughness,
        .metallic = row.metallic,
    };
}

} // namespace derivean::catalog
