#pragma once

#include "interior/schema/MantleProfile.hpp"
#include "magma/schema/MagmaOcean.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::magma {

[[nodiscard]] std::optional<MagmaOcean> initializeMagmaOcean(const sphere::VoronoiSphereGrid& grid, std::uint64_t seed,
                                                             const chemistry::ElementMasses& elements,
                                                             const interior::MantleProfile& profile);

} // namespace derivean::simulation::magma
