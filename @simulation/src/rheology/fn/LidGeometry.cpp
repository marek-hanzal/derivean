// SoA P1 surface-element geometry, sequential shear/bulk stencils, and 1st/2nd-ring flank stencils.
#include "rheology/fn/LidMomentumInternal.hpp"

#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>

namespace derivean::rheology {
namespace {

int localVertex(const grid::IcoTriangle& face, int cell) {
    return face.v[0] == cell ? 0 : (face.v[1] == cell ? 1 : 2);
}

// The grid orders the adjacent edges CCW. Take the triangle following the
// edge's neighbour in that order so the row visits each incident face once.
int incidentFace(const grid::IcoGrid& grid, int cell, int side) {
    const auto& edge = grid.edges[size_t(grid.cellEdges[size_t(cell)][side])];
    const auto& face = grid.triangles[size_t(edge.triA)];
    return face.v[(localVertex(face, cell) + 1) % 3] == grid.neighbors[size_t(cell)][side] ? edge.triA : edge.triB;
}

PlanarStrain basisStrain(TangentVector value, TangentVector gradient) {
    return {value.x * gradient.x, value.y * gradient.y, 0.5 * (value.x * gradient.y + value.y * gradient.x)};
}

double shearInner(PlanarStrain a, PlanarStrain b) {
    const double traceProduct = (a.xx + a.yy) * (b.xx + b.yy);
    return a.xx * b.xx + a.yy * b.yy + 2.0 * a.xy * b.xy + traceProduct;
}

Block2x2 shearBlockOf(const BasisStrain& a, const BasisStrain& b) {
    return {shearInner(a[0], b[0]), shearInner(a[0], b[1]),
            shearInner(a[1], b[0]), shearInner(a[1], b[1])};
}

Block2x2 divOuterBlock(TangentVector a, TangentVector b) {
    return {a.x * b.x, a.x * b.y, a.y * b.x, a.y * b.y};
}

LidMomentumGeometry buildGeometry(const grid::IcoGrid& grid, core::Workers* workers) {
    LidMomentumGeometry geometry{.grid = &grid};
    const size_t nCells = size_t(grid.cells);
    const size_t nTris = grid.triangles.size();
    const size_t nEdges = grid.edges.size();
    geometry.frame.resize(nCells);
    geometry.cellFaces.resize(nCells);
    geometry.cellFaceIdx.resize(nCells);
    geometry.cellTriBasis.resize(nCells);
    geometry.cellTriHalfArea.resize(nCells);
    geometry.cellDiagShear.resize(nCells);
    geometry.cellDiagBulk.resize(nCells);
    geometry.triPlane.resize(nTris);
    geometry.triVerts.resize(nTris);
    geometry.triTwiceArea.resize(nTris);
    geometry.triBasis.resize(nTris);
    geometry.triDiv.resize(nTris);
    geometry.triGrad.resize(nTris);
    geometry.edgeTris.resize(nEdges);
    geometry.edgeShear.resize(nEdges);
    geometry.edgeBulk.resize(nEdges);
    geometry.contactFlanks.resize(nEdges);
    geometry.contactSecondRing.resize(nEdges);

    core::Workers* prepWorkers = grid.cells >= 2048 ? workers : nullptr;
    forLidBlocks(grid.cells, prepWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const geometry::Vec3 u = grid.centre[size_t(i)];
            const geometry::Vec3 axis = std::abs(u.z) < 0.9 ? geometry::Vec3{0, 0, 1} : geometry::Vec3{1, 0, 0};
            const geometry::Vec3 x = normalized(cross(axis, u));
            geometry.frame[size_t(i)] = {x, cross(u, x)};
            geometry.cellFaceIdx[size_t(i)].fill(0);
            for (int side = 0; side < grid.degree[size_t(i)]; ++side) {
                const int face = incidentFace(grid, i, side);
                geometry.cellFaces[size_t(i)][side] = {face, uint8_t(localVertex(grid.triangles[size_t(face)], i))};
                geometry.cellFaceIdx[size_t(i)][side] = face;
            }
        }
    });

    // Surface P1 element on the chord plane (Dziuk 1988, Dziuk & Elliott 2013 §4.3, credits/planet.md).
    forLidBlocks(int(nTris), prepWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto& face = grid.triangles[size_t(i)];
            geometry.triVerts[size_t(i)] = face.v;
            const auto [a, b, c] = face.v;
            const geometry::Vec3 ab = (grid.centre[size_t(b)] - grid.centre[size_t(a)]) * geometry::PlanetRadius;
            const geometry::Vec3 ac = (grid.centre[size_t(c)] - grid.centre[size_t(a)]) * geometry::PlanetRadius;
            const geometry::Vec3 normal = cross(ab, ac);
            const double twiceArea = length(normal);
            const double width = length(ab);
            const TangentFrame plane{ab * (1.0 / width), cross(normal * (1.0 / twiceArea), ab * (1.0 / width))};
            const TangentVector gradB{1.0 / width, -dot(ac, plane.x) / twiceArea};
            const TangentVector gradC{0.0, width / twiceArea};
            const std::array gradients{TangentVector{} - gradB - gradC, gradB, gradC};
            TriBasis tb{};
            TriDiv td{};
            for (int j = 0; j < 3; ++j) {
                const TangentFrame& node = geometry.frame[size_t(face.v[j])];
                tb.basis[j] = {basisStrain(plane.coordinates(node.x), gradients[j]),
                               basisStrain(plane.coordinates(node.y), gradients[j])};
                td.div[j] = {tb.basis[j][0].xx + tb.basis[j][0].yy,
                             tb.basis[j][1].xx + tb.basis[j][1].yy};
            }
            geometry.triPlane[size_t(i)] = plane;
            geometry.triTwiceArea[size_t(i)] = twiceArea;
            geometry.triBasis[size_t(i)] = tb;
            geometry.triDiv[size_t(i)] = td;
            geometry.triGrad[size_t(i)] = {gradB, gradC};
        }
    });

    // Precompute sequential symmetric cell-diagonal shear & bulk blocks, plus per-cell
    // triangle basis and half-area (eliminates random triangle gathers on every Picard pass).
    forLidBlocks(grid.cells, prepWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto& faces = geometry.cellFaces[size_t(i)];
            auto& cBasis = geometry.cellTriBasis[size_t(i)];
            auto& cHalfArea = geometry.cellTriHalfArea[size_t(i)];
            auto& dShear = geometry.cellDiagShear[size_t(i)];
            auto& dBulk = geometry.cellDiagBulk[size_t(i)];
            for (int side = 0; side < grid.degree[size_t(i)]; ++side) {
                const int triIdx = faces[side].face;
                const uint8_t v = faces[side].localVert;
                const BasisStrain& bs = geometry.triBasis[size_t(triIdx)].basis[v];
                cBasis[side] = bs;
                cHalfArea[side] = 0.5 * geometry.triTwiceArea[size_t(triIdx)];
                const Block2x2 sb = shearBlockOf(bs, bs);
                dShear[side] = {sb.xx, sb.xy, sb.yy};
                const TangentVector dv = geometry.triDiv[size_t(triIdx)].div[v];
                dBulk[side] = {dv.x * dv.x, dv.x * dv.y, dv.y * dv.y};
            }
        }
    });

    // Precompute sequential edge-oriented shear & bulk blocks and 1st/2nd-ring contact flanks.
    forLidBlocks(int(nEdges), prepWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto& e = grid.edges[size_t(i)];
            const auto& fA = grid.triangles[size_t(e.triA)];
            const auto& fB = grid.triangles[size_t(e.triB)];
            const uint8_t lA = uint8_t(localVertex(fA, e.left));
            const uint8_t rA = uint8_t(localVertex(fA, e.right));
            const uint8_t lB = uint8_t(localVertex(fB, e.left));
            const uint8_t rB = uint8_t(localVertex(fB, e.right));
            const auto& tbA = geometry.triBasis[size_t(e.triA)];
            const auto& tbB = geometry.triBasis[size_t(e.triB)];
            const auto& tdA = geometry.triDiv[size_t(e.triA)];
            const auto& tdB = geometry.triDiv[size_t(e.triB)];
            geometry.edgeTris[size_t(i)] = {e.triA, e.triB};
            geometry.edgeShear[size_t(i)] = {
                shearBlockOf(tbA.basis[lA], tbA.basis[rA]),
                shearBlockOf(tbB.basis[lB], tbB.basis[rB])
            };
            geometry.edgeBulk[size_t(i)] = {
                divOuterBlock(tdA.div[lA], tdA.div[rA]),
                divOuterBlock(tdB.div[lB], tdB.div[rB])
            };

            const std::array endpoints{e.left, e.right};
            const double flankTol = 0.1 * length(grid.centre[size_t(e.right)] - grid.centre[size_t(e.left)]);
            EdgeSecondRing secondRing{};
            const geometry::Vec3 edgeMid = normalized(grid.centre[size_t(e.left)] + grid.centre[size_t(e.right)]);
            for (int side = 0; side < 2; ++side) {
                const int cell = endpoints[side];
                const int other = endpoints[1 - side];
                const double sideSign = side == 0 ? -1.0 : 1.0;
                const geometry::Vec3 outward = e.normal * sideSign;
                uint8_t mask = 0;
                for (int bit = 0; bit < grid.degree[size_t(cell)]; ++bit) {
                    const auto& face = grid.triangles[size_t(geometry.cellFaces[size_t(cell)][bit].face)];
                    if (dot(outward, grid.centre[size_t(face.v[0])]) > flankTol
                        && dot(outward, grid.centre[size_t(face.v[1])]) > flankTol
                        && dot(outward, grid.centre[size_t(face.v[2])]) > flankTol) {
                        mask |= uint8_t(1u << bit);
                    }
                }
                geometry.contactFlanks[size_t(i)][size_t(side)] = mask;

                // Precompute deduplicated 2nd-ring intact-plate triangles within the physical
                // lithospheric flexural stress-transfer horizon (~250 km; Watts 2001) so flank
                // contact compression stays metric rather than leaking 480 km across coarse L5 grids.
                constexpr double MaxFlankStressChord = 250'000.0 / geometry::PlanetRadius;
                uint8_t count = 0;
                auto& dst = secondRing.tris[size_t(side)];
                for (int k = 0; k < grid.degree[size_t(cell)]; ++k) {
                    const int nb = grid.neighbors[size_t(cell)][k];
                    if (nb == other) continue;
                    const geometry::Vec3 rel = grid.centre[size_t(nb)] - grid.centre[size_t(cell)];
                    if (dot(rel, e.normal) * sideSign <= 0.0) continue;
                    for (int fk = 0; fk < grid.degree[size_t(nb)]; ++fk) {
                        const int32_t fIdx = geometry.cellFaces[size_t(nb)][fk].face;
                        const auto [va, vb, vc] = grid.triangles[size_t(fIdx)].v;
                        if (va == cell || vb == cell || vc == cell || va == other || vb == other || vc == other) continue;
                        if (length(grid.triangles[size_t(fIdx)].circumcentre - edgeMid) > MaxFlankStressChord) continue;
                        bool seen = false;
                        for (uint8_t s = 0; s < count; ++s) {
                            if (dst[s] == fIdx) { seen = true; break; }
                        }
                        if (!seen) {
                            assert(count < dst.size());
                            if (count < dst.size()) dst[count++] = fIdx;
                        }
                    }
                }
                secondRing.count[size_t(side)] = count;
            }
            geometry.contactSecondRing[size_t(i)] = secondRing;
        }
    });

    geometry.multigrid = buildLidMultigridHierarchy(grid, geometry.frame);
    return geometry;
}

} // namespace

std::shared_ptr<const LidMomentumGeometry> prepareLidMomentumGeometry(const grid::IcoGrid& grid, core::Workers* workers) {
    // Solve viscoplastic plate mechanics natively on authoritative L5 (and any diagnostic grid level)
    // using the exact O(N) geometric multigrid V-cycle PCG hierarchy without coarsening bypasses.
    return std::make_shared<const LidMomentumGeometry>(buildGeometry(grid, workers));
}

} // namespace derivean::rheology
