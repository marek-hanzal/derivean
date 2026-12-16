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

// Compact C^1 strike-aligned fracture-fissure injection kernel with recessed axial vent cleft (zero for |s|>=1 or
// |n|>=1), paired with its exact normalized 2D integral over [-1, 1] x [-1, 1].
[[nodiscard]] double evaluateCompactFissureConduitKernel(double normalizedStrike, double normalizedNormal,
                                                         double axialCleftFraction) noexcept;

[[nodiscard]] double computeCompactFissureConduitIntegral(double axialCleftFraction) noexcept;

// Separates regional flood-sheet baselines from genuine localized eruptive excess on L_surface and injects only the
// conserved excess volume into narrow stress-aligned fracture fissures on Stage A (256 m), so subsequent
// StepConservativeGravityCurrent steps flow and solidify lava downhill across real topography (Huppert 1982;
// Griffiths & Fink 1992). Returns true when any localized excess fluid volume is present in the tile neighborhood.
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
