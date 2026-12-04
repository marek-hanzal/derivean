#pragma once

#include "geometry/type/Vec3.hpp"
#include "tectonics/type/StructuralFabric.hpp"
#include "tectonics/type/TectonicsContext.hpp"

#include <cstddef>
#include <span>

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

// Thermal-chemical cratonic root maturity threshold separating long-term stable cratons
// from young/mobile non-cratonic continental crust (Jordan 1978; Lee et al. 2011).
inline constexpr double CratonStabilityKeelThreshold = 0.25;

// Symmetric 3x3 rank-1 nematic tensor n (x) n used for sign-flip-free fabric averaging
// and conservative transport on S^2.
struct NematicTensor {
    double xx{}, yy{}, zz{}, xy{}, xz{}, yz{};
};

NematicTensor nematicOuter(geometry::Vec3 unitAxis, double weight);
void decomposeTangentNematic(const NematicTensor& q, geometry::Vec3 unitNormal,
                             double totalWeight, geometry::Vec3& outAxis, float& outAnisotropy);

// Classifies active TectonicRegime, coarse depositional FaciesShare, and decoupled
// petrology::Basement (gating Basement::Craton strictly on cratonKeel > 0.25) for one cell.
void classifyCellRegimeBasementAndFacies(const TectonicsContext& ctx, std::size_t idx,
                                         double dtYears, double jamThicknessM,
                                         double vThreshEdge, bool hasActiveClosing,
                                         bool hasActiveOpening, bool hasActiveTransform,
                                         bool hasPassiveOceanNeighbor,
                                         BoundaryClass dominantEdgeBoundary,
                                         CellFabric& cell);

// Integrates per-step edge kinematics (throw, strike-slip, boundary class), per-cell
// structural fabric, burial/exhumation history, facies shares, and decoupled basement/regime.
void updateStructuralFabric(const TectonicsContext& ctx, double dtYears,
                            std::span<const double> stepEdgeSlip,
                            core::Workers* workers = nullptr);

} // namespace derivean::tectonics
