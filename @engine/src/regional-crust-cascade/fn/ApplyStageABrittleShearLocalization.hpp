#pragma once

#include "regional-crust-cascade/fn/StepStageATectonicFlexure.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Evaluates exact finite-volume divergence of a cell-centered horizontal tectonic mass-transfer flux vector Q [m^2]
// onto elevationMetersInOut in double precision (eliminating float32 cancellation across 20-55 km regional belts).
// When zeroExteriorBoundaryFlux is true, conserves total volume strictly to floating-point precision.
void applyConservativeVectorFluxDivergence(std::uint32_t sideCells, std::span<const float> cellSpacingMetersU,
                                           std::span<const float> cellSpacingMetersV,
                                           std::span<const float> cellAreaSquareMeters,
                                           std::span<const glm::vec3> tangentUnitU,
                                           std::span<const glm::vec3> tangentUnitV,
                                           std::span<const core::Vector3Double> massTransferFluxVectorsSquareMeters,
                                           bool zeroExteriorBoundaryFlux, std::vector<float>& elevationMetersInOut,
                                           std::vector<float>& deltaElevationOut, core::WorkQueue* workQueue = nullptr);

void applyConservativeVectorFluxDivergence(std::uint32_t sideCells, std::span<const float> cellSpacingMetersU,
                                           std::span<const float> cellSpacingMetersV,
                                           std::span<const float> cellAreaSquareMeters,
                                           std::span<const glm::vec3> tangentUnitU,
                                           std::span<const glm::vec3> tangentUnitV,
                                           std::span<const glm::vec3> massTransferFluxVectorsSquareMeters,
                                           bool zeroExteriorBoundaryFlux, std::vector<float>& elevationMetersInOut,
                                           std::vector<float>& deltaElevationOut, core::WorkQueue* workQueue = nullptr);

// Solves non-periodic brittle fault-step shock sharpening, rift-axis graben subsidence, and asymmetric convergent
// thrust-ridge compression on Stage A (256 m) strictly from irregular L_surface elevation, damage, and plate strain
// fields (Anderson 1951; Suppe 1983; Lavier et al. 2000; Turcotte & Schubert 2014). Strictly mass/volume conserving via
// finite-volume flux divergence, zero periodic waves, zero procedural noise, zero FaultRegime branching, and exact
// 0.000000000 m on uniform spheres and constant-damage plains.
void applyStageABrittleShearLocalization(const RegionalCrustSourceView& sourceView,
                                         std::span<const core::Vector3Double> cellUnitDirections,
                                         std::span<const std::uint32_t> touchedVoronoiCells,
                                         const StageAKinematicFields& kinematic, RegionalCrustTile& tileInOut,
                                         core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::regionalCrustCascade
