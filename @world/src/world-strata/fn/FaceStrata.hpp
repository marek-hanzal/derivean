#pragma once

#include "world-material/schema/MaterialView.hpp"
#include "world-strata/schema/MaterialStratum.hpp"

namespace derivean::world {

[[nodiscard]] bool appendFaceStrata(const MaterialView& view, unsigned side, VolumeBounds& remaining,
                                    std::vector<MaterialStratum>& strata);

} // namespace derivean::world
