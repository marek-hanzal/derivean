#pragma once
#include "motion-contact/fn/ContactConstraints.hpp"

namespace derivean::simulation::motion {
struct ContactPatch {
    MotionContact contact;
    std::vector<ContactConstraint> rows;
    bool swept = false;
};
} // namespace derivean::simulation::motion
