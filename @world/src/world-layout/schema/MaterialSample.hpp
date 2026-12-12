#pragma once

#include "world-layout/schema/MaterialComponent.hpp"
#include "world-layout/schema/MaterialContact.hpp"
#include "world-layout/schema/MaterialShare.hpp"
#include "world-voxel/schema/VoxelIntersection.hpp"

namespace derivean::world {

struct MaterialSample {
    VoxelIntersection geometry;
    std::vector<MaterialShare> shares;
    std::vector<MaterialContact> contacts;
    std::vector<MaterialComponent> components;
    std::optional<double> minimumSpecificEnthalpy;
    std::optional<double> maximumSpecificEnthalpy;
};

} // namespace derivean::world
