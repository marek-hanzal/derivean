#pragma once

#include "planetary-isostasy/schema/FlexuralConductingEdge.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::planetaryIsostasy {

// Solves the screened-Helmholtz flexural load distribution on a single connected elastic plate component,
// reconstructs antisymmetric fluxes strictly over `componentEdges`, and conservatively projects any sub-tolerance
// negative far-field CG residuals within that component alone so disconnected plates remain bit-identically
// independent.
[[nodiscard]] bool solveConnectedPlateFlexuralComponent(const sphere::VoronoiSphereGrid& grid,
                                                        std::span<const std::uint32_t> componentGlobalCells,
                                                        std::span<const FlexuralConductingEdge> componentEdges,
                                                        std::vector<double>& candidateDistributedForces);

} // namespace derivean::simulation::planetaryIsostasy
