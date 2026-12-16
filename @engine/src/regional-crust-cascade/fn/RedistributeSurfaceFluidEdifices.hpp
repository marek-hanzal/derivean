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

// Exact C^2 compactly supported radial edifice profile with drained summit conduit depression (zero for radius >= 1),
// paired with its closed-form normalized disk integral over [0, 1].
[[nodiscard]] double evaluateCompactEdificeRadialKernel(double normalizedRadiusSquared,
                                                        double summitCollapseFraction) noexcept;

[[nodiscard]] double computeCompactEdificeDiskIntegral(double summitCollapseFraction) noexcept;

// Redistributes smeared L_surface emplaced surface-fluid sheets into conserved-volume permeability-weighted source
// conduits on Stage A (256 m), shaped by EOS liquid viscosity and crustal stress anisotropy (Huppert 1982;
// Griffiths & Fink 1992). Returns true when any positive fluid volume is present in the tile neighborhood.
[[nodiscard]] bool redistributeSurfaceFluidEdifices(const RegionalCrustSourceView& sourceView,
                                                    std::span<const core::Vector3Double> cellUnitDirections,
                                                    std::span<const std::uint32_t> touchedVoronoiCells,
                                                    StageAKinematicFields& kinematicInOut, RegionalCrustTile& tileInOut,
                                                    core::WorkQueue* workQueue = nullptr);

// Closed-domain conserved-volume fluid-sheet localization helper for standalone verification of exact volume
// conservation (< 1e-5 relative error) and EOS-viscosity-controlled edifice slopes.
void redistributeFlatFluidSheetToConduitEdifice(std::uint32_t sideCells, std::span<const float> cellSpacingMetersU,
                                                std::span<const float> cellSpacingMetersV,
                                                std::span<const float> cellAreaSquareMeters,
                                                std::span<const float> rockDamage,
                                                std::span<const float> fluidViscosityPascalSeconds,
                                                std::vector<float>& elevationMetersInOut,
                                                std::vector<float>& emplacedFluidThicknessMetersInOut);

} // namespace derivean::engine::regionalCrustCascade
