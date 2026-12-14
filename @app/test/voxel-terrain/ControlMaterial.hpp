#pragma once

#include "planet-run/service/MaterialColumn.hpp"
#include "voxel-control/ControlMatter.hpp"

namespace derivean::application::test::voxelTerrain {

struct ControlMaterial {
    world::MatterView matter;
    std::shared_ptr<const engine::planetRun::MaterialColumn> column;
};

[[nodiscard]] engine::test::voxelControl::ControlPoints assignMaterial(engine::test::voxelControl::ControlPoints points,
                                                                       bool heatComponentB = false);
[[nodiscard]] ControlMaterial readMaterial(world::MatterView matter);
[[nodiscard]] engine::test::voxelControl::ControlPoints coatedVoxel();

} // namespace derivean::application::test::voxelTerrain
