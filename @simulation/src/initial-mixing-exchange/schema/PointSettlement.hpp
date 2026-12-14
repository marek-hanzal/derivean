#pragma once
#include "initial-mixing-exchange/schema/Claims.hpp"

namespace derivean::simulation::initialMixing::detail {
struct PointSettlement {
    Claims iron;
    Claims silicate;
    Integer ironChange;
    Integer energyChange;
};
} // namespace derivean::simulation::initialMixing::detail
