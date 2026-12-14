#pragma once
#include "motion-gravity-interaction/schema/Interaction.hpp"

namespace derivean::simulation::gravity::affine {
[[nodiscard]] Interaction selfInteraction(const SourceGeometry& source, double massKilograms);
[[nodiscard]] Interaction mutualInteraction(const SourceGeometry& first, const SourceGeometry& second,
                                            world::Vector3Double separationMeters, double firstMassKilograms,
                                            double secondMassKilograms);
} // namespace derivean::simulation::gravity::affine
