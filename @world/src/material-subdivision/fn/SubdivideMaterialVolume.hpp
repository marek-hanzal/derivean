#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-subdivision/schema/MaterialSubdivision.hpp"
#include <expected>
#include <string>

namespace derivean::world {
[[nodiscard]] std::expected<MaterialSubdivision, std::string> subdivideMaterialVolume(const MaterialVolume& parent);
} // namespace derivean::world
