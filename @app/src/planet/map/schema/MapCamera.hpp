#pragma once
#include "voxel-view/schema/Projection.hpp"
#include "voxel-view/schema/View.hpp"
#include <memory>

namespace derivean::application {
// A rapid reopen needs the previous camera without keeping a submitted planet snapshot alive.
struct MapCamera {
    engine::voxelView::View view;
    std::shared_ptr<const engine::voxelView::Projection> projection;
};
} // namespace derivean::application
