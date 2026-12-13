#pragma once
#include "world-cut/schema/CarriedCut.hpp"
#include "world-transfer/schema/MaterialMove.hpp"
#include "world-transfer/schema/ParcelComponent.hpp"
#include "world-voxel/schema/VoxelPart.hpp"

namespace derivean::world {

struct Parcel {
    MaterialMove move;
    std::vector<ParcelComponent> components{};
    std::optional<CarriedCut> cut{};
    AngularMomentum spin{};
    // Freeze both sets of occupied supports before any withdrawal. Receipts
    // retain the independent reference leaves used by the caller.
    std::vector<VoxelPart> sourceRoots{};
    std::vector<VoxelPart> recipientRoots{};
};
} // namespace derivean::world
