#pragma once

#include "magma/schema/MagmaOcean.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::magma {

[[nodiscard]] std::optional<MagmaOcean> initializeMagmaOcean(const sphere::VoronoiSphereGrid& grid, std::uint64_t seed,
                                                             const chemistry::ElementMasses& elements);

} // namespace derivean::simulation::magma
