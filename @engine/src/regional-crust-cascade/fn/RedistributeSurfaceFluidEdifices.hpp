#pragma once

#include "regional-crust-cascade/fn/StepStageATectonicFlexure.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Separates regional flood-sheet baselines from genuine thermodynamically mobile eruptive excess on L_surface and
// redistributes only the conserved excess volume strictly along continuous field-driven curved fractures, fault scarps,
// rift troughs, and topographic valleys via smooth Voronoi partition-of-unity weighting (zero analytical boxes, ovals,
// or pillow stamps; exact zero perturbation on uniform fields and cold solidified rock). Subsequent
// StepConservativeGravityCurrent steps flow and solidify the fluid downhill across real Stage A/B topography
// (Huppert 1982; Griffiths & Fink 1992). Returns true when any mobile excess fluid volume is present in the tile.
[[nodiscard]] bool redistributeSurfaceFluidEdifices(const RegionalCrustSourceView& sourceView,
                                                    std::span<const core::Vector3Double> cellUnitDirections,
                                                    std::span<const std::uint32_t> touchedVoronoiCells,
                                                    StageAKinematicFields& kinematicInOut, RegionalCrustTile& tileInOut,
                                                    core::WorkQueue* workQueue = nullptr);

// Closed-domain conserved-volume fluid-sheet localization helper focusing uniform fluid onto high-damage fracture
// conduits for standalone verification of exact volume conservation (< 1e-5 relative error) and
// EOS-viscosity-controlled gravity-current slopes.
void redistributeFlatFluidSheetToConduitEdifice(std::uint32_t sideCells, std::span<const float> cellSpacingMetersU,
                                                std::span<const float> cellSpacingMetersV,
                                                std::span<const float> cellAreaSquareMeters,
                                                std::span<const float> rockDamage,
                                                std::span<const float> fluidViscosityPascalSeconds,
                                                std::vector<float>& elevationMetersInOut,
                                                std::vector<float>& emplacedFluidThicknessMetersInOut);

} // namespace derivean::engine::regionalCrustCascade
