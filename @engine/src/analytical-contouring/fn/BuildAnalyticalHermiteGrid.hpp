#pragma once

#include "analytical-contouring/schema/AnalyticalContouringResult.hpp"
#include "analytical-contouring/schema/AnalyticalStratifiedField.hpp"
#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

namespace derivean::engine::analyticalContouring {

// Sample an AnalyticalStratifiedField onto a dualContouring::HermiteSampledGrid with exact analytical edge crossings
// and zero finite-difference normal rounding, parallelized deterministically across slices on core::WorkQueue.
[[nodiscard]] dualContouring::HermiteSampledGrid buildAnalyticalHermiteGrid(
    const dualContouring::DualContouringGridSpecification& gridSpecification,
    const AnalyticalStratifiedField& stratifiedField, core::WorkQueue* workQueue = nullptr);

// Extract a Band A feature-preserving Dual Contouring mesh from an AnalyticalStratifiedField, retaining razor-sharp
// dihedral edges across 0.25 m .. 64 m cells.
[[nodiscard]] AnalyticalContouringResult extractAnalyticalStratifiedMesh(
    const dualContouring::DualContouringGridSpecification& gridSpecification,
    const AnalyticalStratifiedField& stratifiedField, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::analyticalContouring
