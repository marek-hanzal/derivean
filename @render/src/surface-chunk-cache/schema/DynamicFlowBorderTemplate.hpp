#pragma once

#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "surface-chunk-cache/schema/DynamicFlowCellTemplate.hpp"

namespace derivean::render::world {

struct DynamicFlowBorderTemplate {
    DynamicFlowCellTemplate flowTemplate{};
    SampledSurfaceCell baseCell{};
};

} // namespace derivean::render::world
