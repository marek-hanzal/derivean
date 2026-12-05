#pragma once

#include "grid/type/IcoGrid.hpp"
#include "rheology/fn/LidMultigrid.hpp"
#include "rheology/type/LidMomentumTypes.hpp"
#include "rheology/type/TangentBlock.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::rheology {

struct PlanarStrain {
    double xx{}, yy{}, xy{};
};

using BasisStrain = std::array<PlanarStrain, 2>;

// Split hot P1 strain basis (144 B) from cold divergence vector (48 B) for tighter cache footprint.
struct TriBasis {
    std::array<BasisStrain, 3> basis{};
};

struct TriDiv {
    std::array<TangentVector, 3> div{};
};

struct TriGrad {
    TangentVector gradB, gradC;
};

struct CellSide {
    int32_t face{};
    uint8_t localVert{};
};

// Sequential edge stiffness blocks pre-transposed to edge orientation (64 B, 1 cache line).
// Incident triangle indices live in edgeTris (8 B/edge) so delta assembly skips unchanged edges cleanly.
struct alignas(64) EdgeShearBlocks {
    Block2x2 shearA{}, shearB{};
};
static_assert(sizeof(EdgeShearBlocks) == 64);

struct EdgeBulkBlocks {
    Block2x2 bulkA{}, bulkB{};
};

// Precomputed deduplicated 2nd-ring intact-plate triangles flanking each side of a dual edge.
// Up to 10 unique triangles flank a degree-6 node (4 + 3 + 3); 12 gives safe headroom.
struct EdgeSecondRing {
    std::array<std::array<int32_t, 12>, 2> tris{};
    std::array<uint8_t, 2> count{};
};

struct TriangleStress {
    double weight{};    // triTwiceArea * harmonicTriLength * compliance
    double scaledLen{}; // harmonicTriLength * compliance (for division-free Reuss strain recovery)
};

struct LidMomentumForcing {
    const grid::IcoGrid* grid{};
    std::vector<double> triBulkWeight;
    std::vector<geometry::Vec3> triPressureForce;
    std::vector<double> triCompliance;
    std::vector<uint8_t> triActive;
    std::vector<double> dragArea;
    std::vector<double> invArea;
    std::vector<TangentVector> rhs;
    std::vector<uint8_t> cellCoupled;
    std::vector<Block2x2> diagBase; // step-invariant dragArea * I + bulk diagonal contribution
    std::vector<Block2x2> edgeBulk; // step-invariant bulk off-diagonal contribution per edge
    double toleranceSquared{};
};

// SoA geometry layout keeps sequential shear/bulk blocks, contact plane frames, and P1 basis
// cleanly separated for high DRAM bandwidth utilization on authoritative L5 (10,242 cells / 20,480 tris).
struct LidMomentumGeometry {
    const grid::IcoGrid* grid{};
    std::vector<TangentFrame> frame;
    std::vector<TangentFrame> triPlane;
    std::vector<std::array<int32_t, 3>> triVerts;
    std::vector<double> triTwiceArea;
    std::vector<TriBasis> triBasis;
    std::vector<TriDiv> triDiv;
    std::vector<TriGrad> triGrad;
    std::vector<std::array<CellSide, 6>> cellFaces;
    std::vector<std::array<int32_t, 6>> cellFaceIdx;
    std::vector<std::array<BasisStrain, 6>> cellTriBasis;
    std::vector<std::array<double, 6>> cellTriHalfArea;
    std::vector<std::array<SymBlock2x2, 6>> cellDiagShear;
    std::vector<std::array<SymBlock2x2, 6>> cellDiagBulk;
    std::vector<std::array<int32_t, 2>> edgeTris;
    std::vector<EdgeShearBlocks> edgeShear;
    std::vector<EdgeBulkBlocks> edgeBulk;
    std::vector<std::array<uint8_t, 2>> contactFlanks;
    std::vector<EdgeSecondRing> contactSecondRing;
    LidMultigridHierarchy multigrid;
};

struct LidMomentumWorkspace {
    std::vector<double> assembledLenSq;
    std::vector<double> invLengthSquared;
    std::vector<double> evalInvLenSq;
    std::vector<uint8_t> cellChanged;
    std::vector<TriangleStress> triangles;
    std::vector<Block2x2> edgeBlocks;
    std::vector<LidRow> rows;
    std::vector<LidRow4F32> rows4F32;
    std::vector<ColBlock2x2F32> invDiagF32;
    std::vector<TangentVector> tangentVelocity, bestTangentVelocity;
    std::vector<double> peakSquared;
    std::vector<TangentVector> applied, residual, direction, preconditioned;
    std::vector<double> partialScalar;
    std::vector<float> cellErrorSq;
    std::vector<LidStrain> squared;
    std::vector<TangentVector> squaredNoShear;
    std::vector<PlanarStrain> triStrain;
    std::vector<PlanarStrain> triDeltaStress;
    std::vector<uint8_t> triChanged;
    std::vector<PlanarStrain> traction;
    std::vector<double> triPlastic;
    LidMomentumForcing forcing;
    LidMultigridWorkspace mg;
    const grid::IcoGrid* mgGrid{};
    const grid::IcoGrid* assembledGrid{};
    bool mgReady{false};
    bool residualExact{true};
};

} // namespace derivean::rheology
