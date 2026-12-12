#pragma once

#include "magma/schema/MagmaOcean.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <memory>

namespace derivean::simulation::magma {

[[nodiscard]] std::shared_ptr<const MagmaOcean> initializeMagmaOcean(const sphere::VoronoiSphereGrid& grid,
                                                                     std::uint64_t seed);

} // namespace derivean::simulation::magma
