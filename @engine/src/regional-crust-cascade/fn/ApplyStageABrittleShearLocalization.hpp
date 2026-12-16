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
// onto elevationMetersInOut. When zeroExteriorBoundaryFlux is true, conserves total volume strictly to float precision.
void applyConservativeVectorFluxDivergence(std::uint32_t sideCells, std::span<const float> cellSpacingMetersU,
                                           std::span<const float> cellSpacingMetersV,
                                           std::span<const float> cellAreaSquareMeters,
                                           std::span<const glm::vec3> tangentUnitU,
                                           std::span<const glm::vec3> tangentUnitV,
                                           std::span<const glm::vec3> massTransferFluxVectorsSquareMeters,
                                           bool zeroExteriorBoundaryFlux, std::vector<float>& elevationMetersInOut,
                                           std::vector<float>& deltaElevationOut, core::WorkQueue* workQueue = nullptr);

// Solves finite-displacement brittle shear localization & elastic-brittle fault-block escarpments on Stage A (256 m)
// directly from L_surface deformation state (Anderson 1951; Suppe 1983; Lavier et al. 2000; Turcotte & Schubert 2014).
// Strictly mass/volume conserving via finite-volume flux divergence, zero procedural noise, zero FaultRegime branching,
// and exact 0.000000000 m on uniform spheres.
void applyStageABrittleShearLocalization(const RegionalCrustSourceView& sourceView,
                                         std::span<const core::Vector3Double> cellUnitDirections,
                                         std::span<const std::uint32_t> touchedVoronoiCells,
                                         const StageAKinematicFields& kinematic, RegionalCrustTile& tileInOut,
                                         core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::regionalCrustCascade
