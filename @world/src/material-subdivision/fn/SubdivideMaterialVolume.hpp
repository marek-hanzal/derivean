#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-subdivision/schema/MaterialSubdivision.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include <expected>
#include <string>

namespace derivean::world {
[[nodiscard]] std::expected<MaterialSubdivision, std::string> subdivideMaterialVolume(
    const MaterialVolume& parent, const ExactMaterialFieldVector& inverseSquaredResolution);
} // namespace derivean::world
