// The P1 membrane shares geometry, strain, and forcing between the
// conjugate-gradient solve and direct force residual (562 lines).
#include "sphere/fn/LidMomentum.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/type/IcoGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace derivean::sim {
namespace {

struct TangentVector {
    double x{}, y{};
};

TangentVector operator+(TangentVector a, TangentVector b) { return {a.x + b.x, a.y + b.y}; }
TangentVector operator-(TangentVector a, TangentVector b) { return {a.x - b.x, a.y - b.y}; }
TangentVector operator*(TangentVector a, double k) { return {a.x * k, a.y * k}; }
double dot(TangentVector a, TangentVector b) { return a.x * b.x + a.y * b.y; }

struct Frame {
    Vec3 x, y;
    TangentVector coordinates(Vec3 v) const { return {dot(v, x), dot(v, y)}; }
    Vec3 vector(TangentVector v) const { return x * v.x + y * v.y; }
};

struct Block {
    double xx{}, xy{}, yx{}, yy{};

    TangentVector apply(TangentVector v) const { return {xx * v.x + xy * v.y, yx * v.x + yy * v.y}; }
    TangentVector transpose(TangentVector v) const { return {xx * v.x + yx * v.y, xy * v.x + yy * v.y}; }
    void add(Block b) { xx += b.xx; xy += b.xy; yx += b.yx; yy += b.yy; }
};

struct PlanarStrain {
    double xx{}, yy{}, xy{};
};

using BasisStrain = std::array<PlanarStrain, 2>;

struct TriangleGeometry {
    std::array<BasisStrain, 3> basis{};
    Frame plane;
    TangentVector gradB, gradC;
    double twiceArea{};
};

struct TriangleStress {
    Vec3 pressureForce{}; // integrated downhill force divided by basal drag, per vertex
    double weight{};
    double bulkWeight{};
};

} // namespace

struct LidMomentumGeometry {
    const IcoGrid* grid{};
    std::vector<Frame> frame;
    std::vector<TriangleGeometry> triangle;
};

namespace {

struct Row {
    Block diagonal, inverse;
    TangentVector rhs;
    double inverseArea{};
};

struct DrivingForce {
    TangentVector rhs, speed;
};

struct Reduction {
    double quadratic{};
    double speedSquared{};
};

constexpr int ItemsPerBlock = 2048;

int blockCount(int items) { return (items + ItemsPerBlock - 1) / ItemsPerBlock; }

template<class Work>
void forBlocks(int count, Workers* workers, const Work& work) {
    const int blocks = blockCount(count);
    const auto range = [&](int begin, int end) {
        for (int block = begin; block < end; ++block) {
            const int first = block * ItemsPerBlock;
            work(block, first, std::min(first + ItemsPerBlock, count));
        }
    };
    if (workers && blocks > 1) workers->parallelFor(blocks, range);
    else range(0, blocks);
}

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

TriangleGeometry triangleGeometry(const IcoGrid& grid, const IcoTriangle& face, std::span<const Frame> frames) {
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
    const Frame plane{ab * (1.0 / width), cross(normal * (1.0 / twiceArea), ab * (1.0 / width))};
    const double inverseHeight = width / twiceArea;
    const TangentVector gradB{1.0 / width, -dot(ac, plane.x) / twiceArea};
    const TangentVector gradC{0.0, inverseHeight};
    const std::array gradients{TangentVector{} - gradB - gradC, gradB, gradC};
    TriangleGeometry result{.plane = plane, .gradB = gradB, .gradC = gradC, .twiceArea = twiceArea};
    for (int i = 0; i < 3; ++i) {
        const Frame& node = frames[face.v[i]];
        result.basis[i] = {basisStrain(plane.coordinates(node.x), gradients[i]),
                           basisStrain(plane.coordinates(node.y), gradients[i])};
    }
    return result;
}

LidMomentumGeometry buildGeometry(const IcoGrid& grid, Workers* workers) {
    LidMomentumGeometry geometry{.grid = &grid};
    geometry.frame.resize(size_t(grid.cells));
    geometry.triangle.resize(grid.triangles.size());
    forBlocks(grid.cells, workers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const Vec3 u = grid.centre[i];
            const Vec3 axis = std::abs(u.z) < 0.9 ? Vec3{0, 0, 1} : Vec3{1, 0, 0};
            const Vec3 x = normalized(cross(axis, u));
            geometry.frame[i] = {x, cross(u, x)};
        }
    });
    forBlocks(int(geometry.triangle.size()), workers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i)
            geometry.triangle[i] = triangleGeometry(grid, grid.triangles[i], geometry.frame);
    });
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

Block contribution(const TriangleGeometry& geometry, const TriangleStress& face, int i, int j) {
    const auto& a = geometry.basis[i];
    const auto& b = geometry.basis[j];
    return {membraneProduct(face, a[0], b[0]), membraneProduct(face, a[0], b[1]),
            membraneProduct(face, a[1], b[0]), membraneProduct(face, a[1], b[1])};
}

DrivingForce drivingForce(const Frame& frame, double dragArea, double inverseArea, bool closed, Vec3 target,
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

void measureResidual(Reduction& stat, const Row& row, TangentVector r, TangentVector preconditioned) {
    stat.quadratic += dot(r, preconditioned);
    stat.speedSquared = std::max(stat.speedSquared, dot(r, r) * row.inverseArea * row.inverseArea);
}

void solve(const IcoGrid& grid, std::span<const Block> edgeBlocks, std::span<const Row> rows,
           std::span<TangentVector> velocity, double toleranceSquared, Workers* workers) {
    std::vector<Reduction> partial(size_t(blockCount(grid.cells)), Reduction{});
    const auto reduce = [&] {
        Reduction result;
        for (const auto& block : partial) {
            result.quadratic += block.quadratic;
            result.speedSquared = std::max(result.speedSquared, block.speedSquared);
        }
        return result;
    };
    // Avoid thread-pool synchronization overhead per CG iteration on L4/L5 meshes
    // where a single serial sweep finishes faster than three barrier wakeups.
    Workers* cgWorkers = grid.cells >= 20000 ? workers : nullptr;
    const auto sweep = [&](const auto& work) { forBlocks(grid.cells, cgWorkers, work); };
    std::vector<TangentVector> applied(velocity.size()), residual(velocity.size()),
        direction(velocity.size()), preconditioned(velocity.size());
    const auto apply = [&](std::span<const TangentVector> input) {
        sweep([&](int block, int first, int last) {
            Reduction stat;
            for (int i = first; i < last; ++i) {
                auto value = rows[i].diagonal.apply(input[i]);
                for (int k = 0; k < grid.degree[i]; ++k) {
                    const auto& edge = edgeBlocks[grid.cellEdges[i][k]];
                    const int j = grid.neighbors[i][k];
                    value = value + (i < j ? edge.apply(input[j]) : edge.transpose(input[j]));
                }
                applied[i] = value;
                stat.quadratic += dot(input[i], value);
            }
            partial[block] = stat;
        });
        return reduce().quadratic;
    };
    const auto restart = [&] {
        apply(velocity);
        sweep([&](int block, int first, int last) {
            Reduction stat;
            for (int i = first; i < last; ++i) {
                residual[i] = rows[i].rhs - applied[i];
                direction[i] = rows[i].inverse.apply(residual[i]);
                measureResidual(stat, rows[i], residual[i], direction[i]);
            }
            partial[block] = stat;
        });
        return reduce();
    };
    const auto converged = [&](Reduction stats) {
        return std::isfinite(stats.quadratic) && stats.speedSquared <= toleranceSquared;
    };

    // Area drag makes the symmetric membrane positive definite. The force
    // tolerance bounds the area-weighted RMS velocity error.
    Reduction current = restart();
    if (converged(current)) return;
    constexpr int MaxIterations = 4096;
    for (int iteration = 0; iteration < MaxIterations; ++iteration) {
        const double work = apply(direction);
        const double step = current.quadratic / work;
        if (!(step > 0.0) || !std::isfinite(step) || !(work > 0.0) || !std::isfinite(work)) {
            if (converged(restart())) return;
            throw std::runtime_error("lid membrane lost positive conjugate-gradient descent");
        }
        sweep([&](int block, int first, int last) {
            Reduction stat;
            for (int i = first; i < last; ++i) {
                velocity[i] = velocity[i] + direction[i] * step;
                residual[i] = residual[i] - applied[i] * step;
                preconditioned[i] = rows[i].inverse.apply(residual[i]);
                measureResidual(stat, rows[i], residual[i], preconditioned[i]);
            }
            partial[block] = stat;
        });
        const Reduction next = reduce();
        if (converged(next)) {
            // Recursive residuals can drift from the force evaluated at u.
            current = restart();
            if (converged(current)) return;
            continue;
        }
        const double beta = next.quadratic / current.quadratic;
        sweep([&](int, int first, int last) {
            for (int i = first; i < last; ++i) direction[i] = preconditioned[i] + direction[i] * beta;
        });
        current = next;
    }
    if (!converged(restart())) throw std::runtime_error("lid membrane did not converge to the force tolerance");
}

void recoverStrain(const IcoGrid& grid, const LidMomentumGeometry& geometry, std::span<const TriangleStress> triangles,
                   std::span<const TangentVector> velocity, std::span<LidStrain> strain, Workers* workers) {
    std::vector<LidStrain> squared(triangles.size());
    forBlocks(int(triangles.size()), workers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            if (triangles[i].weight == 0.0) continue;
            const auto local = faceStrain(grid.triangles[i], geometry.triangle[i], velocity);
            const double shear = 0.5 * (local.xx - local.yy);
            const double vertical = -(local.xx + local.yy);
            squared[i] = {0.5 * (local.xx * local.xx + local.yy * local.yy + vertical * vertical) + local.xy * local.xy,
                          shear * shear + local.xy * local.xy};
        }
    });
    forBlocks(grid.cells, workers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            double area = 0.0, totalStrain = 0.0, totalShear = 0.0;
            for (int side = 0; side < grid.degree[i]; ++side) {
                const int face = incidentFace(grid, i, side);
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
    return std::make_shared<const LidMomentumGeometry>(buildGeometry(grid, workers));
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

    const auto temporary = prepared ? LidMomentumGeometry{} : buildGeometry(grid, workers);
    const auto& geometry = prepared ? *prepared : temporary;
    const auto& frames = geometry.frame;
    std::vector<TriangleStress> triangles(grid.triangles.size());
    forBlocks(int(triangles.size()), workers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i)
            triangles[i] = triangleStress(grid.triangles[i], geometry.triangle[i], lengthSquared, columnStress);
    });
    // Both rows use the same off-diagonal block in opposite orientations,
    // preserving symmetry without having workers scatter into shared rows.
    std::vector<Block> edgeBlocks(grid.edges.size());
    forBlocks(int(edgeBlocks.size()), workers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto& edge = grid.edges[i];
            for (const int n : {edge.triA, edge.triB}) {
                if (triangles[n].weight == 0.0) continue;
                const auto& face = grid.triangles[n];
                edgeBlocks[i].add(contribution(geometry.triangle[n], triangles[n],
                    localVertex(face, edge.left), localVertex(face, edge.right)));
            }
        }
    });
    std::vector<Row> rows(target.size());
    std::vector<TangentVector> tangentVelocity(target.size());
    std::vector<double> peakSquared(size_t(blockCount(cells)), 0.0);
    forBlocks(cells, workers, [&](int block, int first, int last) {
        double peak = 0.0;
        for (int i = first; i < last; ++i) {
            const double area = grid.area[i];
            const double drag = basalDragScale.empty() ? 1.0 : basalDragScale[i];
            const double dragArea = area * drag;
            const double inverseArea = 1.0 / area;
            Block diagonal{dragArea, 0.0, 0.0, dragArea};
            Vec3 pressureForce{};
            bool coupled = false;
            for (int side = 0; side < grid.degree[i]; ++side) {
                const int triangle = incidentFace(grid, i, side);
                const auto& face = triangles[triangle];
                if (face.weight == 0.0) continue;
                const int vertex = localVertex(grid.triangles[triangle], i);
                diagonal.add(contribution(geometry.triangle[triangle], face, vertex, vertex));
                pressureForce = pressureForce + face.pressureForce;
                coupled = true;
            }
            const double inverseDet = 1.0 / (diagonal.xx * diagonal.yy - diagonal.xy * diagonal.yx);
            const Block inverse{diagonal.yy * inverseDet, -diagonal.xy * inverseDet,
                                -diagonal.yx * inverseDet, diagonal.xx * inverseDet};
            const auto [rhs, forcing] = drivingForce(frames[i], dragArea, inverseArea, lengthSquared[i] > 0.0, target[i],
                columnStress.empty() ? nullptr : &pressureForce, slabPull.empty() ? nullptr : &slabPull[i]);
            rows[i] = {diagonal, inverse, rhs, inverseArea};
            tangentVelocity[i] = coupled ? frames[i].coordinates(velocity[i]) : rhs * (1.0 / dragArea);
            peak = std::max(peak, dot(forcing, forcing));
        }
        peakSquared[block] = peak;
    });
    if (cells == 0) return;
    const double toleranceSquared = forceToleranceSquared(*std::max_element(peakSquared.begin(), peakSquared.end()));
    solve(grid, edgeBlocks, rows, tangentVelocity, toleranceSquared, workers);
    forBlocks(cells, workers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) velocity[i] = frames[i].vector(tangentVelocity[i]);
    });
    if (!strain.empty()) recoverStrain(grid, geometry, triangles, tangentVelocity, strain, workers);
}

double lidMomentumForceError(const IcoGrid& grid, std::span<const double> lengthSquared,
                             std::span<const Vec3> target, std::span<const Vec3> velocity, Workers* workers,
                             std::span<const LidColumnStress> columnStress, std::span<const Vec3> slabPull,
                             const LidMomentumGeometry& geometry, std::span<const double> basalDragScale) {
    validateFields(grid, lengthSquared, target, velocity, columnStress, slabPull, &geometry, basalDragScale);
    if (grid.cells == 0) return 0.0;

    std::vector<TangentVector> tangentVelocity(velocity.size());
    forBlocks(grid.cells, workers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) tangentVelocity[i] = geometry.frame[i].coordinates(velocity[i]);
    });
    struct FaceResponse {
        TriangleStress stress;
        PlanarStrain strain;
    };
    std::vector<FaceResponse> faces(grid.triangles.size());
    forBlocks(int(faces.size()), workers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            auto& response = faces[i];
            response.stress = triangleStress(grid.triangles[i], geometry.triangle[i], lengthSquared, columnStress);
            if (response.stress.weight != 0.0)
                response.strain = faceStrain(grid.triangles[i], geometry.triangle[i], tangentVelocity);
        }
    });

    struct ForcePeak {
        double residualSquared{}, forcingSquared{};
    };
    std::vector<ForcePeak> partial(size_t(blockCount(grid.cells)), ForcePeak{});
    forBlocks(grid.cells, workers, [&](int block, int first, int last) {
        ForcePeak peak;
        for (int i = first; i < last; ++i) {
            const double area = grid.area[i];
            const double drag = basalDragScale.empty() ? 1.0 : basalDragScale[i];
            const double dragArea = area * drag;
            const double inverseArea = 1.0 / area;
            auto applied = tangentVelocity[i] * dragArea;
            Vec3 pressureForce{};
            // Contract the current strain with each test basis directly.
            // Each row gathers its own incident forces in mesh order.
            for (int side = 0; side < grid.degree[i]; ++side) {
                const int face = incidentFace(grid, i, side);
                const auto& [stress, strain] = faces[face];
                if (stress.weight == 0.0) continue;
                const int vertex = localVertex(grid.triangles[face], i);
                const auto& [x, y] = geometry.triangle[face].basis[vertex];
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
        partial[block] = peak;
    });
    ForcePeak peak;
    for (const auto& block : partial) {
        peak.residualSquared = std::max(peak.residualSquared, block.residualSquared);
        peak.forcingSquared = std::max(peak.forcingSquared, block.forcingSquared);
    }
    return std::sqrt(peak.residualSquared / forceToleranceSquared(peak.forcingSquared));
}

void lidContactCompression(const IcoGrid& grid, std::span<const double> lengthSquared,
                           std::span<const Vec3> velocity, std::span<double> compression,
                           const LidMomentumGeometry& geometry, Workers* workers) {
    if (compression.size() != grid.edges.size()) throw std::invalid_argument("lid contact fields do not match the grid");
    validateFields(grid, lengthSquared, velocity, velocity, {}, {}, &geometry);
    std::vector<TangentVector> tangent(velocity.size());
    forBlocks(grid.cells, workers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) tangent[i] = geometry.frame[i].coordinates(velocity[i]);
    });
    std::vector<PlanarStrain> traction(grid.triangles.size());
    forBlocks(int(traction.size()), workers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto [a, b, c] = grid.triangles[i].v;
            if (lengthSquared[a] == 0.0 || lengthSquared[b] == 0.0 || lengthSquared[c] == 0.0) continue;
            // The physical membrane stress is 2 η H (E + tr(E) I).
            // Undo the normalization by basal drag and convert years to seconds.
            const double length = (lengthSquared[a] + lengthSquared[b] + lengthSquared[c]) / 3.0;
            const double coefficient = 2.0 * BasalDrag * length / JulianYear;
            const auto strain = faceStrain(grid.triangles[i], geometry.triangle[i], tangent);
            traction[i] = {coefficient * (2.0 * strain.xx + strain.yy),
                           coefficient * (strain.xx + 2.0 * strain.yy), coefficient * strain.xy};
        }
    });
    forBlocks(int(grid.edges.size()), workers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto& edge = grid.edges[i];
            double normalLoad = 0.0;
            for (int face : {edge.triA, edge.triB}) {
                const auto [x, y] = geometry.triangle[face].plane.coordinates(edge.normal);
                const auto [xx, yy, xy] = traction[face];
                normalLoad += (xx * x * x + 2.0 * xy * x * y + yy * y * y) / (x * x + y * y);
            }
            compression[i] = std::max(0.0, -0.5 * normalLoad);
        }
    });
}

} // namespace derivean::sim
