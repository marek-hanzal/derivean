#pragma once
#include "world-cut/schema/CarriedCut.hpp"
#include "world-transfer/schema/MaterialMove.hpp"
#include "world-transfer/schema/ParcelComponent.hpp"

namespace derivean::world {

struct Parcel {
    MaterialMove move;
    std::vector<ParcelComponent> components{};
    std::optional<CarriedCut> cut{};
    AngularMomentum spin{};
};
} // namespace derivean::world
