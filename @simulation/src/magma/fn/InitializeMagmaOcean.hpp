#pragma once

#include "formation/schema/PreImpactState.hpp"
#include "impact/schema/ImpactBudget.hpp"
#include "interior/schema/MantleProfile.hpp"
#include "magma/schema/MagmaOcean.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <optional>

namespace derivean::simulation::magma {

[[nodiscard]] std::optional<MagmaOcean> initializeMagmaOcean(const sphere::VoronoiSphereGrid& grid,
                                                             const chemistry::ElementMasses& elements,
                                                             const interior::MantleProfile& profile,
                                                             const formation::PreImpactState& contact,
                                                             const impact::ImpactBudget& budget);

} // namespace derivean::simulation::magma
