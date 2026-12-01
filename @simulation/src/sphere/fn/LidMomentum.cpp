// The P1 membrane shares geometry, strain, and forcing between the
// multigrid-preconditioned conjugate-gradient solve and direct force residual (1050 lines).
#include "sphere/fn/LidMomentum.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/LidBlock.hpp"
#include "sphere/fn/LidMultigrid.hpp"
#include "sphere/fn/SphereProfile.hpp"
#include "sphere/type/IcoGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace derivean::sim {
namespace {

struct PlanarStrain {
    double xx{}, yy{}, xy{};
};

using BasisStrain = std::array<PlanarStrain, 2>;

struct TriangleGeometry {
    std::array<BasisStrain, 3> basis{};
    std::array<TangentVector, 3> div{};
    std::array<Block2x2, 3> shearDiag{};
    std::array<Block2x2, 3> shearEdge{}; // (0,1), (1,2), (2,0)
    TangentFrame plane;
    TangentVector gradB, gradC;
    double twiceArea{};
};

struct CellSide {
    int32_t face{};
    uint8_t localVert{};
};

struct EdgeTri {
    int32_t triA{}, triB{};
    uint8_t lA{}, rA{}, lB{}, rB{};
};

struct TriangleStress {
    Vec3 pressureForce{}; // integrated downhill force divided by basal drag, per vertex
    double weight{};
    double bulkWeight{};
};

struct DrivingForce {
    TangentVector rhs, speed;
};

struct Reduction {
    double quadratic{};
    double speedSquared{};
};

struct FaceResponse {
    TriangleStress stress;
    PlanarStrain strain;
};

struct ForcePeak {
    double residualSquared{}, forcingSquared{};
};

} // namespace

struct LidMomentumForcing {
    const IcoGrid* grid{};
    std::vector<double> triBulkWeight;
    std::vector<Vec3> triPressureForce;
    std::vector<uint8_t> triActive;
    std::vector<double> dragArea;
    std::vector<double> invArea;
    std::vector<TangentVector> rhs;
    std::vector<uint8_t> cellCoupled;
    double toleranceSquared{};
};

namespace {

struct LidSolveWorkspace {
    std::vector<TriangleStress> triangles;
    std::vector<Block2x2> edgeBlocks;
    std::vector<Block2x2> diag, inv;
    std::vector<LidRow> rows;
    std::vector<TangentVector> rhs, tangentVelocity;
    std::vector<double> invArea, peakSquared;
    std::vector<TangentVector> applied, residual, direction, preconditioned;
    std::vector<Reduction> partial;
    std::vector<ForcePeak> forcePartial;
    std::vector<LidStrain> squared;
    std::vector<FaceResponse> faces;
    std::vector<PlanarStrain> traction;
    std::vector<PlanarStrain> triStrain;
    std::vector<double> triPlastic;
    LidMomentumForcing forcing;
    LidMultigridWorkspace mg;
};

LidSolveWorkspace& solveWorkspace() {
    static thread_local LidSolveWorkspace ws;
    return ws;
}

} // namespace

struct LidMomentumGeometry {
    const IcoGrid* grid{};
    std::vector<TangentFrame> frame;
    std::vector<TriangleGeometry> triangle;
    std::vector<std::array<CellSide, 6>> cellFaces;
    std::vector<EdgeTri> edgeTris;
    std::vector<std::array<uint8_t, 2>> contactFlanks;
    LidMultigridHierarchy multigrid;
    std::unique_ptr<LidMomentumGeometry> coarse; // nested L-1 mechanics geometry when level >= 6
};

namespace {

int localVertex(const IcoTriangle& face, int cell) {
    return face.v[0] == cell ? 0 : (face.v[1] == cell ? 1 : 2);
}

// The grid orders the adjacent edges CCW. Take the triangle following the
// edge's neighbour in that order so the row visits each incident face once.
int incidentFace(const IcoGrid& grid, int cell, int side) {
    const auto& edge = grid.edges[grid.cellEdges[cell][side]];
    const auto& face = grid.triangles[edge.triA];
    return face.v[(localVertex(face, cell) + 1) % 3] == grid.neighbors[cell][side] ? edge.triA : edge.triB;
}

void validateFields(const IcoGrid& grid, std::span<const double> lengthSquared,
                    std::span<const Vec3> target, std::span<const Vec3> velocity,
                    std::span<const LidColumnStress> columnStress, std::span<const Vec3> slabPull,
                    const LidMomentumGeometry* geometry, std::span<const double> basalDragScale = {}) {
    if (target.size() != size_t(grid.cells) || velocity.size() != target.size() || lengthSquared.size() != target.size()
        || (!columnStress.empty() && columnStress.size() != target.size())
        || (!slabPull.empty() && slabPull.size() != target.size())
        || (!basalDragScale.empty() && basalDragScale.size() != target.size())
        || (geometry && geometry->grid != &grid))
        throw std::invalid_argument("lid momentum fields do not match the grid");
    for (double length : lengthSquared)
        if (!(length >= 0.0) || !std::isfinite(length)) throw std::invalid_argument("invalid squared lid screening length");
    for (const auto& [potential, bulkLengthSquared] : columnStress)
        if (!std::isfinite(potential) || !std::isfinite(bulkLengthSquared) || bulkLengthSquared < 0.0)
            throw std::invalid_argument("invalid lid column stress");
    for (double scale : basalDragScale)
        if (!(scale > 0.0) || !std::isfinite(scale)) throw std::invalid_argument("invalid basal drag scale");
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

TriangleGeometry triangleGeometry(const IcoGrid& grid, const IcoTriangle& face, std::span<const TangentFrame> frames) {
    const auto [a, b, c] = face.v;
    // Surface P1 element on the chord plane (Dziuk 1988, Dziuk & Elliott
    // 2013 §4.3, credits/planet.md). The gradients and area use metres.
    // A rigid rotation is affine on the chords. The projected gradient stays
    // skew, so the membrane exerts no traction on it.
    const Vec3 ab = (grid.centre[b] - grid.centre[a]) * PlanetRadius;
    const Vec3 ac = (grid.centre[c] - grid.centre[a]) * PlanetRadius;
    const Vec3 normal = cross(ab, ac);
    const double twiceArea = length(normal);
    const double width = length(ab);
    const TangentFrame plane{ab * (1.0 / width), cross(normal * (1.0 / twiceArea), ab * (1.0 / width))};
    const double inverseHeight = width / twiceArea;
    const TangentVector gradB{1.0 / width, -dot(ac, plane.x) / twiceArea};
    const TangentVector gradC{0.0, inverseHeight};
    const std::array gradients{TangentVector{} - gradB - gradC, gradB, gradC};
    TriangleGeometry result{.plane = plane, .gradB = gradB, .gradC = gradC, .twiceArea = twiceArea};
    for (int i = 0; i < 3; ++i) {
        const TangentFrame& node = frames[face.v[i]];
        result.basis[i] = {basisStrain(plane.coordinates(node.x), gradients[i]),
                           basisStrain(plane.coordinates(node.y), gradients[i])};
        result.div[i] = {result.basis[i][0].xx + result.basis[i][0].yy,
                         result.basis[i][1].xx + result.basis[i][1].yy};
    }
    for (int i = 0; i < 3; ++i) {
        result.shearDiag[i] = shearBlockOf(result.basis[i], result.basis[i]);
        result.shearEdge[i] = shearBlockOf(result.basis[i], result.basis[(i + 1) % 3]);
    }
    return result;
}

LidMomentumGeometry buildGeometry(const IcoGrid& grid, Workers* workers) {
    LidMomentumGeometry geometry{.grid = &grid};
    geometry.frame.resize(size_t(grid.cells));
    geometry.triangle.resize(grid.triangles.size());
    geometry.cellFaces.resize(size_t(grid.cells));
    geometry.edgeTris.resize(grid.edges.size());
    geometry.contactFlanks.resize(grid.edges.size());
    Workers* prepWorkers = grid.cells >= 4096 ? workers : nullptr;
    forLidBlocks(grid.cells, prepWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const Vec3 u = grid.centre[i];
            const Vec3 axis = std::abs(u.z) < 0.9 ? Vec3{0, 0, 1} : Vec3{1, 0, 0};
            const Vec3 x = normalized(cross(axis, u));
            geometry.frame[i] = {x, cross(u, x)};
            for (int side = 0; side < grid.degree[i]; ++side) {
                const int face = incidentFace(grid, i, side);
                geometry.cellFaces[i][side] = {face, uint8_t(localVertex(grid.triangles[face], i))};
            }
        }
    });
    forLidBlocks(int(geometry.triangle.size()), prepWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i)
            geometry.triangle[i] = triangleGeometry(grid, grid.triangles[i], geometry.frame);
    });
    forLidBlocks(int(grid.edges.size()), prepWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto& e = grid.edges[i];
            const auto& fA = grid.triangles[e.triA];
            const auto& fB = grid.triangles[e.triB];
            geometry.edgeTris[i] = {
                e.triA, e.triB,
                uint8_t(localVertex(fA, e.left)), uint8_t(localVertex(fA, e.right)),
                uint8_t(localVertex(fB, e.left)), uint8_t(localVertex(fB, e.right))
            };
            const std::array endpoints{e.left, e.right};
            const double flankTol = 0.1 * length(grid.centre[e.right] - grid.centre[e.left]);
            for (int side = 0; side < 2; ++side) {
                const int cell = endpoints[side];
                const Vec3 outward = e.normal * (side == 0 ? -1.0 : 1.0);
                uint8_t mask = 0;
                for (int bit = 0; bit < grid.degree[cell]; ++bit) {
                    const auto& face = grid.triangles[geometry.cellFaces[cell][bit].face];
                    // Select flanking faces strictly inside the endpoint's halfspace
                    // (margin 0.1 * chord avoids curved-sphere straddling vertices).
                    if (dot(outward, grid.centre[face.v[0]]) > flankTol
                        && dot(outward, grid.centre[face.v[1]]) > flankTol
                        && dot(outward, grid.centre[face.v[2]]) > flankTol) {
                        mask |= uint8_t(1u << bit);
                    }
                }
                geometry.contactFlanks[i][side] = mask;
            }
        }
    });
    geometry.multigrid = buildLidMultigridHierarchy(grid, geometry.frame);
    return geometry;
}

TriangleStress triangleStress(const IcoTriangle& face, const TriangleGeometry& geometry,
                              std::span<const double> lengthSquared, std::span<const LidColumnStress> columnStress) {
    const auto [a, b, c] = face.v;
    if (lengthSquared[a] == 0.0 || lengthSquared[b] == 0.0 || lengthSquared[c] == 0.0)
        return {}; // A face touching open melt provides a traction-free edge.
    TriangleStress result;
    // P1 strain is constant. Integrating the linear viscosity needs the
    // mean of the nodal coefficients.
    result.weight = geometry.twiceArea * ((lengthSquared[a] + lengthSquared[b] + lengthSquared[c]) / 3.0);
    if (!columnStress.empty()) {
        // Ghosh, Holt & Flesch (2009), Eqs. 5–7, credits/planet.md. The
        // chord-plane gradient of column potential is constant on the face.
        // Differences cancel a constant potential exactly on every face.
        const auto [potentialA, bulkA] = columnStress[a];
        const auto [potentialB, bulkB] = columnStress[b];
        const auto [potentialC, bulkC] = columnStress[c];
        const TangentVector gradient = geometry.gradB * (potentialB - potentialA)
                                      + geometry.gradC * (potentialC - potentialA);
        const double area = 0.5 * geometry.twiceArea;
        result.pressureForce = geometry.plane.vector(gradient) * (-area / 3.0);
        result.bulkWeight = area * ((bulkA + bulkB + bulkC) / 3.0);
    }
    return result;
}

PlanarStrain faceStrain(const IcoTriangle& face, const TriangleGeometry& geometry, std::span<const TangentVector> velocity) {
    PlanarStrain result;
    for (int j = 0; j < 3; ++j) {
        const auto [x, y] = velocity[face.v[j]];
        const auto [a, b] = geometry.basis[j];
        result.xx += a.xx * x + b.xx * y;
        result.yy += a.yy * x + b.yy * y;
        result.xy += a.xy * x + b.xy * y;
    }
    return result;
}

double membraneProduct(const TriangleStress& face, PlanarStrain a, PlanarStrain b) {
    // Incompressibility gives the vertical strain as minus the trace of
    // the in-plane strain (England & McKenzie 1982, corrected 1983).
    // The pressure response adds a positive resistance to area change.
    const double traceProduct = (a.xx + a.yy) * (b.xx + b.yy);
    return face.weight * (a.xx * b.xx + a.yy * b.yy + 2.0 * a.xy * b.xy + traceProduct)
         + face.bulkWeight * traceProduct;
}

inline Block2x2 diagContribution(const TriangleGeometry& g, const TriangleStress& face, int i) {
    const Block2x2& s = g.shearDiag[i];
    const TangentVector d = g.div[i];
    const double w = face.weight, bw = face.bulkWeight;
    return {w * s.xx + bw * d.x * d.x, w * s.xy + bw * d.x * d.y,
            w * s.yx + bw * d.y * d.x, w * s.yy + bw * d.y * d.y};
}

inline Block2x2 offContribution(const TriangleGeometry& g, const TriangleStress& face, int i, int j) {
    const Block2x2 s = ((i + 1) % 3 == j) ? g.shearEdge[i] : transposeBlock(g.shearEdge[j]);
    const TangentVector di = g.div[i], dj = g.div[j];
    const double w = face.weight, bw = face.bulkWeight;
    return {w * s.xx + bw * di.x * dj.x, w * s.xy + bw * di.x * dj.y,
            w * s.yx + bw * di.y * dj.x, w * s.yy + bw * di.y * dj.y};
}

DrivingForce drivingForce(const TangentFrame& frame, double dragArea, double inverseArea, bool closed, Vec3 target,
                          const Vec3* pressure, const Vec3* slabPull) {
    const auto basal = closed ? frame.coordinates(target) : TangentVector{};
    auto rhs = basal * dragArea;
    if (pressure) rhs = rhs + frame.coordinates(*pressure);
    // All row terms are scaled by 1 / reference basal drag and use years.
    if (closed && slabPull) rhs = rhs + frame.coordinates(*slabPull) * (JulianYear / BasalDrag);
    return {rhs, pressure || slabPull ? rhs * inverseArea : basal * (dragArea * inverseArea)};
}

double forceToleranceSquared(double peakForcingSquared) {
    // Resolve to 0.1% of peak forcing or a micrometre per year.
    return std::max(1.0e-12, 1.0e-6 * peakForcingSquared);
}

void solve(const LidMomentumGeometry& geometry, LidSolveWorkspace& ws,
           std::span<const TangentVector> rhs, std::span<const double> invArea,
           double toleranceSquared, Workers* workers) {
    const IcoGrid& grid = *geometry.grid;
    const int n = grid.cells;
    const size_t blocks = size_t(lidBlockCount(n));
    ws.partial.resize(blocks);
    ws.applied.resize(size_t(n));
    ws.residual.resize(size_t(n));
    ws.direction.resize(size_t(n));
    ws.preconditioned.resize(size_t(n));

    const auto& diag = ws.diag;
    const auto& inv = ws.inv;
    const auto& edgeBlocks = ws.edgeBlocks;
    auto& velocity = ws.tangentVelocity;
    auto& applied = ws.applied;
    auto& residual = ws.residual;
    auto& direction = ws.direction;
    auto& preconditioned = ws.preconditioned;
    auto& partial = ws.partial;

    const auto reduce = [&] {
        Reduction result;
        for (const auto& block : partial) {
            result.quadratic += block.quadratic;
            result.speedSquared = std::max(result.speedSquared, block.speedSquared);
        }
        return result;
    };

    Workers* cgWorkers = n >= 16384 ? workers : nullptr;
    const auto sweep = [&](const auto& work) { forLidBlocks(n, cgWorkers, work); };

    SphereProfile* prof = activeSphereProfile();
    ScopedSphereTimer solveTimer(prof ? &prof->lidSolveUs : nullptr);
    if (prof) prof->lidSolves.fetch_add(1, std::memory_order_relaxed);

    buildLidRows(grid, diag, edgeBlocks, ws.rows, cgWorkers);
    const LidRow* __restrict rowPtr = ws.rows.data();

    const auto apply = [&](std::span<const TangentVector> input) {
        const TangentVector* __restrict uPtr = input.data();
        sweep([&](int block, int first, int last) {
            Reduction stat;
            for (int i = first; i < last; ++i) {
                const TangentVector value = applyLidRow(rowPtr[size_t(i)], uPtr, i);
                applied[size_t(i)] = value;
                stat.quadratic += dot(uPtr[size_t(i)], value);
            }
            partial[size_t(block)] = stat;
        });
        return reduce().quadratic;
    };

    bool mgReady = false;
    const auto ensureMg = [&] {
        if (mgReady) return;
        setupLidMultigrid(geometry.multigrid, diag, inv, edgeBlocks, ws.mg, workers);
        mgReady = true;
    };

    const auto precondition = [&](std::span<const TangentVector> r, std::span<TangentVector> z) {
        ensureMg();
        applyLidMultigridVcycle(geometry.multigrid, ws.rows, inv, ws.mg, r, z, cgWorkers);
        sweep([&](int block, int first, int last) {
            Reduction stat;
            for (int i = first; i < last; ++i) {
                stat.quadratic += dot(r[size_t(i)], z[size_t(i)]);
                const double invA = invArea[size_t(i)];
                stat.speedSquared = std::max(stat.speedSquared, dot(r[size_t(i)], r[size_t(i)]) * invA * invA);
            }
            partial[size_t(block)] = stat;
        });
        Reduction stats = reduce();
        if (!(stats.quadratic > 0.0) || !std::isfinite(stats.quadratic)) {
            sweep([&](int block, int first, int last) {
                Reduction stat;
                for (int i = first; i < last; ++i) {
                    z[size_t(i)] = inv[size_t(i)].apply(r[size_t(i)]);
                    stat.quadratic += dot(r[size_t(i)], z[size_t(i)]);
                    const double invA = invArea[size_t(i)];
                    stat.speedSquared = std::max(stat.speedSquared, dot(r[size_t(i)], r[size_t(i)]) * invA * invA);
                }
                partial[size_t(block)] = stat;
            });
            stats = reduce();
        }
        return stats;
    };

    const auto checkResidualOnly = [&] {
        sweep([&](int block, int first, int last) {
            Reduction stat;
            for (int i = first; i < last; ++i) {
                const auto r = rhs[size_t(i)] - applied[size_t(i)];
                residual[size_t(i)] = r;
                const double invA = invArea[size_t(i)];
                stat.speedSquared = std::max(stat.speedSquared, dot(r, r) * invA * invA);
            }
            partial[size_t(block)] = stat;
        });
        return reduce().speedSquared;
    };

    const auto restart = [&] {
        apply(velocity);
        const double speedSq = checkResidualOnly();
        if (speedSq <= toleranceSquared) return Reduction{0.0, speedSq};
        return precondition(residual, direction);
    };

    const auto converged = [&](Reduction stats) {
        return std::isfinite(stats.quadratic) && stats.speedSquared <= toleranceSquared;
    };

    // Area drag makes the symmetric membrane positive definite. The force
    // tolerance bounds the area-weighted RMS velocity error.
    // Check warm-start residual first so already-converged solves skip GMG setup.
    apply(velocity);
    if (checkResidualOnly() <= toleranceSquared) return;
    Reduction current = precondition(residual, direction);
    if (converged(current)) return;
    constexpr int MaxIterations = 4096;
    for (int iteration = 0; iteration < MaxIterations; ++iteration) {
        if (prof) prof->lidCgIters.fetch_add(1, std::memory_order_relaxed);
        const double work = apply(direction);
        const double step = current.quadratic / work;
        if (!(step > 0.0) || !std::isfinite(step) || !(work > 0.0) || !std::isfinite(work)) {
            if (converged(restart())) return;
            throw std::runtime_error("lid membrane lost positive conjugate-gradient descent");
        }
        sweep([&](int block, int first, int last) {
            Reduction stat;
            for (int i = first; i < last; ++i) {
                velocity[size_t(i)] = velocity[size_t(i)] + direction[size_t(i)] * step;
                const auto r = residual[size_t(i)] - applied[size_t(i)] * step;
                residual[size_t(i)] = r;
                const double invA = invArea[size_t(i)];
                stat.speedSquared = std::max(stat.speedSquared, dot(r, r) * invA * invA);
            }
            partial[size_t(block)] = stat;
        });
        const double speedSq = reduce().speedSquared;
        if (speedSq <= toleranceSquared) {
            // Recursive residuals can drift from the force evaluated at u.
            current = restart();
            if (converged(current)) return;
            continue;
        }
        const Reduction next = precondition(residual, preconditioned);
        if (converged(next)) {
            current = restart();
            if (converged(current)) return;
            continue;
        }
        const double beta = next.quadratic / current.quadratic;
        sweep([&](int, int first, int last) {
            for (int i = first; i < last; ++i)
                direction[size_t(i)] = preconditioned[size_t(i)] + direction[size_t(i)] * beta;
        });
        current = next;
    }
    if (!converged(restart())) throw std::runtime_error("lid membrane did not converge to the force tolerance");
}

void recoverStrain(const IcoGrid& grid, const LidMomentumGeometry& geometry, std::span<const TriangleStress> triangles,
                   std::span<const TangentVector> velocity, std::span<LidStrain> strain,
                   std::vector<LidStrain>& squared, Workers* workers) {
    squared.assign(triangles.size(), LidStrain{});
    Workers* workPool = grid.cells >= 4096 ? workers : nullptr;
    forLidBlocks(int(triangles.size()), workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            if (triangles[i].weight == 0.0) continue;
            const auto local = faceStrain(grid.triangles[i], geometry.triangle[i], velocity);
            const double shear = 0.5 * (local.xx - local.yy);
            const double vertical = -(local.xx + local.yy);
            squared[i] = {0.5 * (local.xx * local.xx + local.yy * local.yy + vertical * vertical) + local.xy * local.xy,
                          shear * shear + local.xy * local.xy};
        }
    });
    forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            double area = 0.0, totalStrain = 0.0, totalShear = 0.0;
            const auto& faces = geometry.cellFaces[i];
            for (int side = 0; side < grid.degree[i]; ++side) {
                const int face = faces[side].face;
                const double weight = triangles[face].weight > 0.0 ? 0.5 * geometry.triangle[face].twiceArea : 0.0;
                area += weight;
                totalStrain += weight * squared[face].strain;
                totalShear += weight * squared[face].shear;
            }
            strain[i] = area > 0.0 ? LidStrain{std::sqrt(totalStrain / area), std::sqrt(totalShear / area)} : LidStrain{};
        }
    });
}

} // namespace

std::shared_ptr<const LidMomentumGeometry> prepareLidMomentumGeometry(const IcoGrid& grid, Workers* workers) {
    auto geometry = std::make_shared<LidMomentumGeometry>(buildGeometry(grid, workers));
    if (grid.level >= 6 && !geometry->multigrid.coarseGrids.empty()) {
        // Construct nested L-1 (~223 km) mechanics geometry at its permanent heap address
        // so coarseGrid lifetime matches LidMomentumGeometry (Brandt 1977; Watts 2001).
        geometry->coarse = std::make_unique<LidMomentumGeometry>(
            buildGeometry(geometry->multigrid.coarseGrids.back(), workers));
    }
    return geometry;
}

const LidMomentumGeometry* lidMomentumCoarseGeometry(const LidMomentumGeometry& geometry) {
    return geometry.coarse.get();
}

const IcoGrid& lidMomentumGrid(const LidMomentumGeometry& geometry) {
    return *geometry.grid;
}

const MgTransition& lidMomentumCoarseTransition(const LidMomentumGeometry& geometry) {
    return geometry.multigrid.transitions.back();
}

void recoverLidStrain(const IcoGrid& grid, std::span<const double> lidThickness,
                      std::span<const Vec3> velocity, std::span<LidStrain> strain,
                      const LidMomentumGeometry& geometry, Workers* workers) {
    if (lidThickness.size() != size_t(grid.cells) || velocity.size() != size_t(grid.cells)
        || strain.size() != size_t(grid.cells) || geometry.grid != &grid)
        throw std::invalid_argument("lid strain fields do not match the grid");
    const int cells = grid.cells;
    if (cells == 0) return;
    Workers* workPool = cells >= 4096 ? workers : nullptr;
    auto& ws = solveWorkspace();
    ws.tangentVelocity.resize(size_t(cells));
    forLidBlocks(cells, workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i)
            ws.tangentVelocity[size_t(i)] = geometry.frame[size_t(i)].coordinates(velocity[size_t(i)]);
    });
    ws.triangles.resize(grid.triangles.size());
    forLidBlocks(int(grid.triangles.size()), workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto [a, b, c] = grid.triangles[size_t(i)].v;
            const bool active = lidThickness[size_t(a)] > 0.0 && lidThickness[size_t(b)] > 0.0
                             && lidThickness[size_t(c)] > 0.0;
            ws.triangles[size_t(i)] = TriangleStress{{}, active ? 1.0 : 0.0, 0.0};
        }
    });
    recoverStrain(grid, geometry, ws.triangles, ws.tangentVelocity, strain, ws.squared, workers);
}

void solveLidMomentum(const IcoGrid& grid, std::span<const double> lengthSquared,
                      std::span<const Vec3> target, std::span<Vec3> velocity, Workers* workers,
                      std::span<LidStrain> strain, std::span<const LidColumnStress> columnStress,
                      std::span<const Vec3> slabPull, const LidMomentumGeometry* prepared,
                      std::span<const double> basalDragScale) {
    const int cells = grid.cells;
    if (!strain.empty() && strain.size() != target.size())
        throw std::invalid_argument("lid momentum fields do not match the grid");
    validateFields(grid, lengthSquared, target, velocity, columnStress, slabPull, prepared, basalDragScale);
    if (cells == 0) return;

    const auto temporary = prepared ? LidMomentumGeometry{} : buildGeometry(grid, workers);
    const auto& geometry = prepared ? *prepared : temporary;
    const auto& frames = geometry.frame;
    Workers* asmWorkers = cells >= 4096 ? workers : nullptr;

    auto& ws = solveWorkspace();
    ws.triangles.resize(grid.triangles.size());
    forLidBlocks(int(ws.triangles.size()), asmWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i)
            ws.triangles[i] = triangleStress(grid.triangles[i], geometry.triangle[i], lengthSquared, columnStress);
    });
    // Both rows use the same off-diagonal block in opposite orientations,
    // preserving symmetry without having workers scatter into shared rows.
    ws.edgeBlocks.resize(grid.edges.size());
    forLidBlocks(int(ws.edgeBlocks.size()), asmWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const EdgeTri& et = geometry.edgeTris[i];
            Block2x2 block{};
            if (ws.triangles[et.triA].weight != 0.0)
                block.add(offContribution(geometry.triangle[et.triA], ws.triangles[et.triA], et.lA, et.rA));
            if (ws.triangles[et.triB].weight != 0.0)
                block.add(offContribution(geometry.triangle[et.triB], ws.triangles[et.triB], et.lB, et.rB));
            ws.edgeBlocks[i] = block;
        }
    });
    ws.diag.resize(size_t(cells));
    ws.inv.resize(size_t(cells));
    ws.rhs.resize(size_t(cells));
    ws.invArea.resize(size_t(cells));
    ws.tangentVelocity.resize(size_t(cells));
    ws.peakSquared.assign(size_t(lidBlockCount(cells)), 0.0);
    forLidBlocks(cells, asmWorkers, [&](int block, int first, int last) {
        double peak = 0.0;
        for (int i = first; i < last; ++i) {
            const double area = grid.area[i];
            const double drag = basalDragScale.empty() ? 1.0 : basalDragScale[i];
            const double dragArea = area * drag;
            const double inverseArea = 1.0 / area;
            Block2x2 diagonal{dragArea, 0.0, 0.0, dragArea};
            Vec3 pressureForce{};
            bool coupled = false;
            const auto& faces = geometry.cellFaces[i];
            for (int side = 0; side < grid.degree[i]; ++side) {
                const int triIdx = faces[side].face;
                const auto& face = ws.triangles[triIdx];
                if (face.weight == 0.0) continue;
                diagonal.add(diagContribution(geometry.triangle[triIdx], face, faces[side].localVert));
                pressureForce = pressureForce + face.pressureForce;
                coupled = true;
            }
            const auto [rhs, forcing] = drivingForce(frames[i], dragArea, inverseArea, lengthSquared[i] > 0.0, target[i],
                columnStress.empty() ? nullptr : &pressureForce, slabPull.empty() ? nullptr : &slabPull[i]);
            ws.diag[i] = diagonal;
            ws.inv[i] = invertBlock(diagonal);
            ws.rhs[i] = rhs;
            ws.invArea[i] = inverseArea;
            ws.tangentVelocity[i] = coupled ? frames[i].coordinates(velocity[i]) : rhs * (1.0 / dragArea);
            peak = std::max(peak, dot(forcing, forcing));
        }
        ws.peakSquared[size_t(block)] = peak;
    });
    const double toleranceSquared = forceToleranceSquared(*std::max_element(ws.peakSquared.begin(), ws.peakSquared.end()));
    solve(geometry, ws, ws.rhs, ws.invArea, toleranceSquared, workers);
    forLidBlocks(cells, asmWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) velocity[i] = frames[i].vector(ws.tangentVelocity[i]);
    });
    if (!strain.empty()) recoverStrain(grid, geometry, ws.triangles, ws.tangentVelocity, strain, ws.squared, workers);
}

double lidMomentumForceError(const IcoGrid& grid, std::span<const double> lengthSquared,
                             std::span<const Vec3> target, std::span<const Vec3> velocity, Workers* workers,
                             std::span<const LidColumnStress> columnStress, std::span<const Vec3> slabPull,
                             const LidMomentumGeometry& geometry, std::span<const double> basalDragScale) {
    validateFields(grid, lengthSquared, target, velocity, columnStress, slabPull, &geometry, basalDragScale);
    if (grid.cells == 0) return 0.0;
    Workers* workPool = grid.cells >= 4096 ? workers : nullptr;

    auto& ws = solveWorkspace();
    ws.tangentVelocity.resize(velocity.size());
    forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) ws.tangentVelocity[i] = geometry.frame[i].coordinates(velocity[i]);
    });
    auto& faces = ws.faces;
    faces.resize(grid.triangles.size());
    forLidBlocks(int(faces.size()), workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            auto& response = faces[i];
            response.stress = triangleStress(grid.triangles[i], geometry.triangle[i], lengthSquared, columnStress);
            if (response.stress.weight != 0.0)
                response.strain = faceStrain(grid.triangles[i], geometry.triangle[i], ws.tangentVelocity);
        }
    });

    ws.forcePartial.assign(size_t(lidBlockCount(grid.cells)), ForcePeak{});
    auto& partial = ws.forcePartial;
    forLidBlocks(grid.cells, workPool, [&](int block, int first, int last) {
        ForcePeak peak;
        for (int i = first; i < last; ++i) {
            const double area = grid.area[i];
            const double drag = basalDragScale.empty() ? 1.0 : basalDragScale[i];
            const double dragArea = area * drag;
            const double inverseArea = 1.0 / area;
            auto applied = ws.tangentVelocity[i] * dragArea;
            Vec3 pressureForce{};
            // Contract the current strain with each test basis directly.
            // Each row gathers its own incident forces in mesh order.
            const auto& cellFaces = geometry.cellFaces[i];
            for (int side = 0; side < grid.degree[i]; ++side) {
                const int face = cellFaces[side].face;
                const auto& [stress, strain] = faces[face];
                if (stress.weight == 0.0) continue;
                const auto& [x, y] = geometry.triangle[face].basis[cellFaces[side].localVert];
                applied = applied + TangentVector{membraneProduct(stress, x, strain), membraneProduct(stress, y, strain)};
                pressureForce = pressureForce + stress.pressureForce;
            }
            const auto [rhs, forcing] = drivingForce(geometry.frame[i], dragArea, inverseArea, lengthSquared[i] > 0.0, target[i],
                columnStress.empty() ? nullptr : &pressureForce, slabPull.empty() ? nullptr : &slabPull[i]);
            const auto residual = rhs - applied;
            const double residualSquared = dot(residual, residual) * inverseArea * inverseArea;
            const double forcingSquared = dot(forcing, forcing);
            if (!std::isfinite(residualSquared) || !std::isfinite(forcingSquared))
                peak.residualSquared = std::numeric_limits<double>::infinity();
            else {
                peak.residualSquared = std::max(peak.residualSquared, residualSquared);
                peak.forcingSquared = std::max(peak.forcingSquared, forcingSquared);
            }
        }
        partial[size_t(block)] = peak;
    });
    ForcePeak peak;
    for (const auto& block : partial) {
        peak.residualSquared = std::max(peak.residualSquared, block.residualSquared);
        peak.forcingSquared = std::max(peak.forcingSquared, block.forcingSquared);
    }
    return std::sqrt(peak.residualSquared / forceToleranceSquared(peak.forcingSquared));
}

const LidMomentumForcing& prepareLidMomentumForcing(const IcoGrid& grid, std::span<const double> lidThickness,
                                                    std::span<const Vec3> target,
                                                    std::span<const LidColumnStress> columnStress,
                                                    std::span<const Vec3> slabPull,
                                                    const LidMomentumGeometry& geometry,
                                                    std::span<const double> basalDragScale, Workers* workers,
                                                    std::span<const double> passiveDragScale) {
    const int cells = grid.cells;
    if (!passiveDragScale.empty() && passiveDragScale.size() != size_t(cells))
        throw std::invalid_argument("passive drag scale does not match the grid");
    for (double p : passiveDragScale)
        if (!(p >= 0.0) || !std::isfinite(p)) throw std::invalid_argument("invalid passive drag scale");
    const size_t triCount = grid.triangles.size();
    Workers* workPool = cells >= 4096 ? workers : nullptr;
    auto& ws = solveWorkspace();
    auto& f = ws.forcing;
    f.grid = &grid;
    f.triBulkWeight.resize(triCount);
    f.triPressureForce.resize(triCount);
    f.triActive.resize(triCount);
    forLidBlocks(int(triCount), workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto [a, b, c] = grid.triangles[size_t(i)].v;
            if (lidThickness[size_t(a)] <= 0.0 || lidThickness[size_t(b)] <= 0.0 || lidThickness[size_t(c)] <= 0.0) {
                f.triActive[size_t(i)] = 0;
                f.triBulkWeight[size_t(i)] = 0.0;
                f.triPressureForce[size_t(i)] = {};
                continue;
            }
            f.triActive[size_t(i)] = 1;
            if (!columnStress.empty()) {
                const auto& g = geometry.triangle[size_t(i)];
                const auto [potentialA, bulkA] = columnStress[size_t(a)];
                const auto [potentialB, bulkB] = columnStress[size_t(b)];
                const auto [potentialC, bulkC] = columnStress[size_t(c)];
                const TangentVector gradient = g.gradB * (potentialB - potentialA)
                                              + g.gradC * (potentialC - potentialA);
                const double area = 0.5 * g.twiceArea;
                f.triPressureForce[size_t(i)] = g.plane.vector(gradient) * (-area / 3.0);
                f.triBulkWeight[size_t(i)] = area * ((bulkA + bulkB + bulkC) / 3.0);
            } else {
                f.triPressureForce[size_t(i)] = {};
                f.triBulkWeight[size_t(i)] = 0.0;
            }
        }
    });

    f.dragArea.resize(size_t(cells));
    f.invArea.resize(size_t(cells));
    f.rhs.resize(size_t(cells));
    f.cellCoupled.resize(size_t(cells));
    ws.peakSquared.assign(size_t(lidBlockCount(cells)), 0.0);
    forLidBlocks(cells, workPool, [&](int block, int first, int last) {
        double peak = 0.0;
        for (int i = first; i < last; ++i) {
            const double area = grid.area[size_t(i)];
            const double basalDrag = basalDragScale.empty() ? 1.0 : basalDragScale[size_t(i)];
            const double passiveDrag = passiveDragScale.empty() ? 0.0 : passiveDragScale[size_t(i)];
            const double basalDragArea = area * basalDrag;
            // Passive slab resistance enters the LHS diagonal only (resisting motion
            // relative to the stationary deep mantle; Buffett & Rowley 2006) without
            // amplifying mantle basal traction on the RHS.
            const double totalDragArea = area * (basalDrag + passiveDrag);
            const double inverseArea = 1.0 / area;
            Vec3 pressureForce{};
            uint8_t coupled = 0;
            const auto& faces = geometry.cellFaces[size_t(i)];
            for (int side = 0; side < grid.degree[size_t(i)]; ++side) {
                const int triIdx = faces[side].face;
                if (!f.triActive[size_t(triIdx)]) continue;
                pressureForce = pressureForce + f.triPressureForce[size_t(triIdx)];
                coupled = 1;
            }
            const auto [rhs, forcing] = drivingForce(geometry.frame[size_t(i)], basalDragArea, inverseArea,
                lidThickness[size_t(i)] > 0.0, target[size_t(i)],
                columnStress.empty() ? nullptr : &pressureForce, slabPull.empty() ? nullptr : &slabPull[size_t(i)]);
            f.dragArea[size_t(i)] = totalDragArea;
            f.invArea[size_t(i)] = inverseArea;
            f.rhs[size_t(i)] = rhs;
            f.cellCoupled[size_t(i)] = coupled;
            peak = std::max(peak, dot(forcing, forcing));
        }
        ws.peakSquared[size_t(block)] = peak;
    });
    f.toleranceSquared = forceToleranceSquared(*std::max_element(ws.peakSquared.begin(), ws.peakSquared.end()));
    return f;
}

void solveLidMomentumPrepared(const IcoGrid& grid, std::span<const double> lengthSquared,
                              std::span<Vec3> velocity, Workers* workers, std::span<LidStrain> strain,
                              const LidMomentumGeometry& geometry, const LidMomentumForcing& forcing) {
    const int cells = grid.cells;
    if (cells == 0) return;
    const auto& frames = geometry.frame;
    Workers* asmWorkers = cells >= 4096 ? workers : nullptr;

    auto& ws = solveWorkspace();
    ws.triangles.resize(grid.triangles.size());
    forLidBlocks(int(ws.triangles.size()), asmWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            if (!forcing.triActive[size_t(i)]) {
                ws.triangles[size_t(i)] = {};
                continue;
            }
            const auto [a, b, c] = grid.triangles[size_t(i)].v;
            const double w = geometry.triangle[size_t(i)].twiceArea
                           * ((lengthSquared[size_t(a)] + lengthSquared[size_t(b)] + lengthSquared[size_t(c)]) / 3.0);
            ws.triangles[size_t(i)] = {{}, w, forcing.triBulkWeight[size_t(i)]};
        }
    });
    ws.edgeBlocks.resize(grid.edges.size());
    forLidBlocks(int(ws.edgeBlocks.size()), asmWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const EdgeTri& et = geometry.edgeTris[size_t(i)];
            Block2x2 block{};
            if (forcing.triActive[size_t(et.triA)])
                block.add(offContribution(geometry.triangle[size_t(et.triA)], ws.triangles[size_t(et.triA)], et.lA, et.rA));
            if (forcing.triActive[size_t(et.triB)])
                block.add(offContribution(geometry.triangle[size_t(et.triB)], ws.triangles[size_t(et.triB)], et.lB, et.rB));
            ws.edgeBlocks[size_t(i)] = block;
        }
    });
    ws.diag.resize(size_t(cells));
    ws.inv.resize(size_t(cells));
    ws.tangentVelocity.resize(size_t(cells));
    forLidBlocks(cells, asmWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const double dragArea = forcing.dragArea[size_t(i)];
            Block2x2 diagonal{dragArea, 0.0, 0.0, dragArea};
            const auto& faces = geometry.cellFaces[size_t(i)];
            for (int side = 0; side < grid.degree[size_t(i)]; ++side) {
                const int triIdx = faces[side].face;
                if (!forcing.triActive[size_t(triIdx)]) continue;
                diagonal.add(diagContribution(geometry.triangle[size_t(triIdx)], ws.triangles[size_t(triIdx)], faces[side].localVert));
            }
            ws.diag[size_t(i)] = diagonal;
            ws.inv[size_t(i)] = invertBlock(diagonal);
            ws.tangentVelocity[size_t(i)] = forcing.cellCoupled[size_t(i)]
                ? frames[size_t(i)].coordinates(velocity[size_t(i)])
                : forcing.rhs[size_t(i)] * (1.0 / dragArea);
        }
    });
    solve(geometry, ws, forcing.rhs, forcing.invArea, forcing.toleranceSquared, workers);
    forLidBlocks(cells, asmWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) velocity[size_t(i)] = frames[size_t(i)].vector(ws.tangentVelocity[size_t(i)]);
    });
    if (!strain.empty()) recoverStrain(grid, geometry, ws.triangles, ws.tangentVelocity, strain, ws.squared, workers);
}

double lidMomentumForceErrorPrepared(const IcoGrid& grid, std::span<const double> lengthSquared,
                                     std::span<const Vec3> velocity, Workers* workers,
                                     const LidMomentumGeometry& geometry, const LidMomentumForcing& forcing) {
    if (grid.cells == 0) return 0.0;
    Workers* workPool = grid.cells >= 4096 ? workers : nullptr;
    auto& ws = solveWorkspace();
    ws.tangentVelocity.resize(velocity.size());
    forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) ws.tangentVelocity[size_t(i)] = geometry.frame[size_t(i)].coordinates(velocity[size_t(i)]);
    });
    auto& faces = ws.faces;
    faces.resize(grid.triangles.size());
    forLidBlocks(int(faces.size()), workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            auto& response = faces[size_t(i)];
            if (!forcing.triActive[size_t(i)]) {
                response.stress = {};
                continue;
            }
            const auto [a, b, c] = grid.triangles[size_t(i)].v;
            const double w = geometry.triangle[size_t(i)].twiceArea
                           * ((lengthSquared[size_t(a)] + lengthSquared[size_t(b)] + lengthSquared[size_t(c)]) / 3.0);
            response.stress = {{}, w, forcing.triBulkWeight[size_t(i)]};
            response.strain = faceStrain(grid.triangles[size_t(i)], geometry.triangle[size_t(i)], ws.tangentVelocity);
        }
    });

    ws.forcePartial.assign(size_t(lidBlockCount(grid.cells)), ForcePeak{});
    auto& partial = ws.forcePartial;
    forLidBlocks(grid.cells, workPool, [&](int block, int first, int last) {
        double maxResSq = 0.0;
        for (int i = first; i < last; ++i) {
            auto applied = ws.tangentVelocity[size_t(i)] * forcing.dragArea[size_t(i)];
            const auto& cellFaces = geometry.cellFaces[size_t(i)];
            for (int side = 0; side < grid.degree[size_t(i)]; ++side) {
                const int face = cellFaces[side].face;
                if (!forcing.triActive[size_t(face)]) continue;
                const auto& [stress, strain] = faces[size_t(face)];
                const auto& [x, y] = geometry.triangle[size_t(face)].basis[cellFaces[side].localVert];
                applied = applied + TangentVector{membraneProduct(stress, x, strain), membraneProduct(stress, y, strain)};
            }
            const auto residual = forcing.rhs[size_t(i)] - applied;
            const double invA = forcing.invArea[size_t(i)];
            const double resSq = dot(residual, residual) * invA * invA;
            if (!std::isfinite(resSq)) maxResSq = std::numeric_limits<double>::infinity();
            else maxResSq = std::max(maxResSq, resSq);
        }
        partial[size_t(block)] = {maxResSq, 0.0};
    });
    double maxResSq = 0.0;
    for (const auto& block : partial) maxResSq = std::max(maxResSq, block.residualSquared);
    return std::sqrt(maxResSq / forcing.toleranceSquared);
}

void lidContactCompression(const IcoGrid& grid, std::span<const double> lengthSquared,
                           std::span<const Vec3> velocity, std::span<double> compression,
                           const LidMomentumGeometry& geometry, Workers* workers,
                           std::span<const double> nodalPlasticFraction,
                           std::span<double> localizedClosing) {
    if (compression.size() != grid.edges.size()) throw std::invalid_argument("lid contact fields do not match the grid");
    const bool wantLocalized = !localizedClosing.empty();
    if (wantLocalized && (localizedClosing.size() != grid.edges.size()
                          || nodalPlasticFraction.size() != size_t(grid.cells)))
        throw std::invalid_argument("lid localization fields do not match the grid");
    validateFields(grid, lengthSquared, velocity, velocity, {}, {}, &geometry);
    Workers* workPool = grid.cells >= 4096 ? workers : nullptr;
    auto& ws = solveWorkspace();
    ws.tangentVelocity.resize(velocity.size());
    forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) ws.tangentVelocity[i] = geometry.frame[i].coordinates(velocity[i]);
    });
    auto& traction = ws.traction;
    traction.assign(grid.triangles.size(), PlanarStrain{});
    if (wantLocalized) {
        ws.triStrain.assign(grid.triangles.size(), PlanarStrain{});
        ws.triPlastic.assign(grid.triangles.size(), -1.0); // <0 marks open/unsupported face
    }
    forLidBlocks(int(traction.size()), workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto [a, b, c] = grid.triangles[i].v;
            if (lengthSquared[a] == 0.0 || lengthSquared[b] == 0.0 || lengthSquared[c] == 0.0) continue;
            // The physical membrane stress is 2 η H (E + tr(E) I).
            // Undo the normalization by basal drag and convert years to seconds.
            const double length = (lengthSquared[a] + lengthSquared[b] + lengthSquared[c]) / 3.0;
            const double coefficient = 2.0 * BasalDrag * length / JulianYear;
            const auto strain = faceStrain(grid.triangles[i], geometry.triangle[i], ws.tangentVelocity);
            traction[i] = {coefficient * (2.0 * strain.xx + strain.yy),
                           coefficient * (strain.xx + 2.0 * strain.yy), coefficient * strain.xy};
            if (wantLocalized) {
                ws.triStrain[i] = strain;
                ws.triPlastic[i] = std::clamp(
                    (nodalPlasticFraction[a] + nodalPlasticFraction[b] + nodalPlasticFraction[c]) / 3.0, 0.0, 1.0);
            }
        }
    });
    forLidBlocks(int(grid.edges.size()), workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto& edge = grid.edges[i];
            double normalLoad = 0.0;
            for (int face : {edge.triA, edge.triB}) {
                const auto [x, y] = geometry.triangle[face].plane.coordinates(edge.normal);
                const auto [xx, yy, xy] = traction[face];
                normalLoad += (xx * x * x + 2.0 * xy * x * y + yy * y * y) / (x * x + y * y);
            }
            compression[i] = std::max(0.0, -0.5 * normalLoad);
            if (!wantLocalized) continue;
            localizedClosing[i] = 0.0;
            // Subduction initiation requires plastic convergence localized onto a fault
            // rather than spread across a diffuse bending zone (Gurnis et al. 2004;
            // Li & Gurnis 2024, credits/planet.md). Compare bridge shortening against
            // the strict halfspace flanking faces on both sides of the edge.
            auto faceShortening = [&](int face) {
                const auto [x, y] = geometry.triangle[face].plane.coordinates(edge.normal);
                const auto [xx, yy, xy] = ws.triStrain[face];
                const double norm = (xx * x * x + 2.0 * xy * x * y + yy * y * y) / (x * x + y * y);
                const double total = std::max(0.0, -norm);
                return std::array{total, ws.triPlastic[face] * total};
            };
            double bridgeArea = 0.0, bridgeTotal = 0.0, bridgePlastic = 0.0;
            for (int face : {edge.triA, edge.triB}) {
                const double area = 0.5 * geometry.triangle[face].twiceArea;
                bridgeArea += area;
                if (ws.triPlastic[face] < 0.0) continue;
                const auto [total, plastic] = faceShortening(face);
                bridgeTotal += area * total;
                bridgePlastic += area * plastic;
            }
            if (!(bridgePlastic > 0.0)) continue;
            double flankTotal = 0.0, flankPlastic = 0.0;
            bool bothFlanksSupported = true;
            const std::array endpoints{edge.left, edge.right};
            for (int side = 0; side < 2; ++side) {
                const int cell = endpoints[side];
                const uint8_t mask = geometry.contactFlanks[i][side];
                double sideTotal = 0.0, sidePlastic = 0.0;
                bool supported = false;
                for (int bit = 0; bit < grid.degree[cell]; ++bit) {
                    if (!(mask & (1u << bit))) continue;
                    const int face = geometry.cellFaces[cell][bit].face;
                    if (ws.triPlastic[face] < 0.0) continue;
                    supported = true;
                    const auto [total, plastic] = faceShortening(face);
                    sideTotal = std::max(sideTotal, total);
                    sidePlastic = std::max(sidePlastic, plastic);
                }
                flankTotal += sideTotal;
                flankPlastic += sidePlastic;
                bothFlanksSupported &= supported;
            }
            if (!bothFlanksSupported) continue;
            // Require >= 10% local convergence peak above the flank average (0.55 * sum):
            // rejects uniform/smooth compressive halos, monotonic ramps, and weaker parallel
            // back-trench rows while firing cleanly on continental margins and ocean-ocean faults.
            const double excessTotal = bridgeTotal / bridgeArea - 0.55 * flankTotal;
            const double excessPlastic = bridgePlastic / bridgeArea - 0.55 * flankPlastic;
            if (excessTotal > 1e-12 && excessPlastic > 1e-12) {
                const double chordM = PlanetRadius * length(grid.centre[edge.right] - grid.centre[edge.left]);
                const double rate = chordM * std::min(excessTotal, excessPlastic);
                if (std::isfinite(rate)) localizedClosing[i] = rate;
            }
        }
    });
}

} // namespace derivean::sim
