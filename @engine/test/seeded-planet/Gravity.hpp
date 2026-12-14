#pragma once
#include "gravity/schema/GravityMechanics.hpp"

namespace derivean::engine::test::seededStudy {
void compareMechanics(const simulation::gravity::GravityMechanics& actual,
                      const simulation::gravity::GravityMechanics& expected);
void compareGravity(const simulation::gravity::GravityMechanics& current,
                    const simulation::gravity::GravityMechanics& baseline);
} // namespace derivean::engine::test::seededStudy
