#pragma once
#include "interior/schema/MantleShell.hpp"

namespace derivean::simulation::motion {
struct ReferenceLayer {
    const interior::MantleShell* shell{};
    double enclosedMass{};
    double outerPotential{};
    double samplePotential{};
};
} // namespace derivean::simulation::motion
