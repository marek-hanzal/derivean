#pragma once
#include "insert-motion/schema/InsertBody.hpp"
#include "insert-motion/schema/InsertPortion.hpp"

namespace derivean::simulation::magma::inserts {
struct InsertSystem {
    std::vector<InsertBody> bodies;
    std::vector<InsertPortion> portions;
};
} // namespace derivean::simulation::magma::inserts
