#pragma once

#include "interior/schema/MantleProfile.hpp"
#include "magma/schema/MagmaOcean.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <optional>

namespace derivean::simulation::magma {

[[nodiscard]] std::optional<MagmaOcean> initializeMagmaOcean(const sphere::VoronoiSphereGrid& grid,
                                                             const chemistry::ElementMasses& elements,
                                                             const interior::MantleProfile& profile);

} // namespace derivean::simulation::magma
