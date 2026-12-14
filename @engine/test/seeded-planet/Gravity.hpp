#pragma once
#include "gravity/schema/GravityMechanics.hpp"

namespace derivean::engine::test::seededStudy {
void compareGravity(const simulation::gravity::GravityMechanics& current,
                    const simulation::gravity::GravityMechanics& baseline);
} // namespace derivean::engine::test::seededStudy
