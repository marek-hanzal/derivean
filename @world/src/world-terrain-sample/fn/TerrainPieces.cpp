#include "world-terrain-sample/fn/TerrainPieces.hpp"

#include "world-contact/fn/Window.hpp"
#include "world-cut/fn/SpherePolynomial.hpp"
#include "world-lava/fn/LavaRelief.hpp"
#include "world-terrain-base/fn/TerrainBase.hpp"
#include "world-terrain-sample/fn/ClipTerrain.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/RiftSection.hpp"
#include "world-vector/fn/GeographicTangents.hpp"
#include "world-volume/fn/Volume.hpp"
#include "world-voxel/constant/VoxelSize.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <utility>

namespace derivean::world {
namespace {

double bedThicknessMeters(const Terrain& terrain, Vector3Double direction, std::uint32_t& cell) {
    // Each corner and subdivision centre can have a different angular owner.
    const double base = terrainBaseThicknessMeters(terrain.base, direction, cell);
    if (!std::isfinite(base) || terrain.lava.lobes.empty()) {
        return base;
    }
    return base + lavaThicknessMeters(terrain.lava, cell, direction, terrain.radiusMeters);
}

Vector3Double baseGradient(const TerrainBase& base, Vector3Double direction, double radius) {
    if (base.patches.empty()) {
        return {};
    }
    // Centred differences on the scale of one panel interval. See Driscoll
    // and Braun (5.4.5, 5.5.10) in docs/credits.md. A difference across a
    // fault would move its walls. Small lava lobes have their own derivative.
    const double step = std::cbrt(std::numeric_limits<double>::epsilon()) / base.panelWidth;
    const auto thickness = [&](Vector3Double sample) {
        std::uint32_t cell{};
        return terrainBaseThicknessMeters(base, sample, cell);
    };
    const auto derivative = [&](Vector3Double axis) {
        const auto offset = scaleVector(axis, step);
        const double upper = thickness(normalizeVector(addVectors(direction, offset)));
        const double lower = thickness(normalizeVector(subtractVectors(direction, offset)));
        return scaleVector(axis, (upper - lower) / (2. * radius * step));
    };
    Vector3Double east, north;
    computeGeographicEastNorthTangents(direction, east, north);
    return addVectors(derivative(east), derivative(north));
}

Vector3Double cornerOffset(const MetricCube& cube, unsigned corner, double halfEdge) {
    Vector3Double offset{};
    for (unsigned axis = 0; axis < 3; ++axis) {
        const double sign = (corner & (1u << axis)) ? 1. : -1.;
        offset = addVectors(offset, scaleVector(cube.axes[axis], sign * halfEdge));
    }
    return offset;
}

// Compare the bed at all corners and estimate curvature of the smooth
// spherical coordinates. The position budget is one eighth of a voxel.
// It controls subdivision only. No plane is snapped to a voxel boundary.
bool fitsTangent(const Terrain& terrain, const MetricCube& cube, Vector3Double center, double radius, double reach,
                 double edge, double bed, Vector3Double gradient, std::uint32_t column) {
    constexpr double toleranceMeters = voxelEdgeMeters / 8.;
    const double reference = terrain.radiusMeters;
    const double angularReach = reach / (radius - reach);
    // The radial integral contributes at most (radius + reach) / reference²
    // times reach². The common linear radius denominator adds a second
    // remainder of at most (radius/reference)² * reach² / (radius - reach).
    const double relativeReach = reach / reference;
    const double radialRemainder = relativeReach * relativeReach * (radius + reach + radius * (1. + angularReach));
    if (reference * angularReach * angularReach > toleranceMeters || radialRemainder > toleranceMeters) {
        return false;
    }
    // Bound the error along strike where the profile narrows. At
    // projected radius p the first and second directional derivatives
    // of atan2 are bounded by 1/p and 1/p². Dividing the linear term
    // by the common radius denominator adds the angularReach term.
    for (const auto index : terrainRiftIndices(terrain, column)) {
        if (index >= terrain.rifts.size()) {
            return false;
        }
        const auto& rift = terrain.rifts[index];
        const auto& [normal, strike, up] = rift.frame.axes;
        if (rift.tipLengthMeters == 0. || std::abs(computeDotProduct(center, normal)) >=
                                              reach + (radius + reach) * riftHalfWidthMeters(rift) / reference) {
            continue;
        }
        const double projectedRadius = std::hypot(computeDotProduct(center, strike), computeDotProduct(center, up));
        if (!(projectedRadius > reach)) {
            return false;
        }
        const double strikeReach = reach / (projectedRadius - reach);
        if (reference * strikeReach * (.5 * strikeReach + angularReach) > toleranceMeters) {
            return false;
        }
    }
    const auto direction = scaleVector(center, 1. / radius);
    // Use the clipped column's lobes, even if the centre is on another panel.
    if (!terrain.lava.lobes.empty() && !(lavaBoundaryHeightMeters(terrain.lava, column, direction, reference,
                                                                  angularReach, cube.axes) <= toleranceMeters)) {
        return false;
    }
    for (unsigned corner = 0; corner < 8; ++corner) {
        const auto offset = cornerOffset(cube, corner, edge * .5);
        std::uint32_t cell{};
        const double actual = bedThicknessMeters(terrain, normalizeVector(addVectors(center, offset)), cell);
        const double denominator = 1. + computeDotProduct(direction, offset) / radius;
        const double predicted = bed + computeDotProduct(gradient, offset) / denominator;
        if (!(std::abs(actual - predicted) <= toleranceMeters)) {
            return false;
        }
    }
    return true;
}

bool appendPatch(const Terrain& terrain, const MetricCube& cube, VolumeAddress rock, std::uint32_t column,
                 ContactWindow window, Vector3Double offset, double edge, unsigned depth,
                 std::vector<TerrainPiece>& pieces) {
    const auto center = addVectors(cube.centerMeters, offset);
    const double radius = computeVectorLength(center);
    const double reach = std::sqrt(3.) * .5 * edge;
    if (!(radius > reach)) {
        return false;
    }
    const auto direction = scaleVector(center, 1. / radius);
    std::uint32_t cell{};
    const double bed = bedThicknessMeters(terrain, direction, cell);
    if (!std::isfinite(bed)) {
        return false;
    }
    const double reference = terrain.radiusMeters;
    auto gradient = baseGradient(terrain.base, direction, radius);
    if (!terrain.lava.lobes.empty()) {
        gradient = addVectors(gradient, lavaGradient(terrain.lava, cell, direction, reference, radius));
    }
    if (!std::isfinite(computeVectorLengthSquared(gradient))) {
        return false;
    }
    if (fitsTangent(terrain, cube, center, radius, reach, edge, bed, gradient, column)) {
        // Compare in equivalent metres before inverting the radial volume
        // integral. Its derivative is (radius/reference)^2. Multiplying the
        // signed difference by r/r0 adds the product-rule term rise/r0.
        // Every roof and floor uses the same vertical coordinate.
        const double height = evaluateSphere(cube.centerMeters, reference, offset) / (radius + reference);
        const double ratio = radius / reference;
        const double rise = equivalentHeightMeters(reference, height) - bed;
        const TerrainTangent tangent{offset,
                                     direction,
                                     reference,
                                     radius,
                                     reach,
                                     rise,
                                     subtractVectors(scaleVector(direction, ratio * ratio + rise / radius), gradient)};
        return clipTerrain(cube, tangent, rock, std::move(window), terrain.rifts, terrainRiftIndices(terrain, column),
                           pieces);
    }

    // Bound the number of octants entering the pairwise contact query.
    // Reject unresolved curvature instead of returning an invented fill.
    constexpr unsigned maximumDepth = 3;
    if (depth == maximumDepth) {
        return false;
    }
    for (unsigned corner = 0; corner < 8; ++corner) {
        auto child = window;
        for (unsigned axis = 0; axis < 3; ++axis) {
            const double sign = (corner & (1u << axis)) ? -1. : 1.;
            const auto normal = scaleVector(cube.axes[axis], sign);
            intersection::restrictWindow(child, {normal, computeDotProduct(normal, offset)});
        }
        const auto childOffset = addVectors(offset, cornerOffset(cube, corner, edge * .25));
        if (intersection::windowVolume(child, cube) != 0. &&
            !appendPatch(terrain, cube, rock, column, std::move(child), childOffset, edge * .5, depth + 1, pieces)) {
            return false;
        }
    }
    return true;
}

} // namespace

bool appendTerrainPieces(const Terrain& terrain, const WorldGrid& grid, const MetricCube& cube, std::uint32_t cellIndex,
                         std::vector<TerrainPiece>& pieces) {
    const double volume = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    const auto& radii = grid.sphericalRadiiMeters;
    const auto surface = std::ranges::find(radii, grid.planetRadiusMeters);
    if (!(volume > 0.) || !std::isnormal(volume) || !grid.panelWidth || cellIndex >= grid.totalCellCount ||
        terrain.base.panelWidth != grid.panelWidth || terrain.radiusMeters != grid.planetRadiusMeters ||
        surface == radii.end() || surface == radii.begin() || std::next(surface) == radii.end() ||
        terrain.offsets.size() != grid.totalCellCount + 1 ||
        terrain.offsets[cellIndex] > terrain.offsets[cellIndex + 1] ||
        terrain.offsets[cellIndex + 1] > terrain.indices.size()) {
        return false;
    }
    const auto layer = grid.transitionIntervals + static_cast<std::uint32_t>(surface - radii.begin() - 1);
    const auto rock = columnAddress(grid, layer, cellIndex);
    auto window = intersection::cellWindow(grid, cube, rock);
    window.lower.reset();
    window.upper.reset();
    const double expected = intersection::windowVolume(window, cube);
    if (expected == 0.) {
        return true;
    }
    const auto start = pieces.size();
    if (!appendPatch(terrain, cube, rock, cellIndex, std::move(window), {}, cube.edgeMeters, 0, pieces)) {
        pieces.resize(start);
        return false;
    }

    const double roundoff = 256. * std::numeric_limits<double>::epsilon() * volume;
    std::size_t next = start;
    double total = 0.;
    for (auto index = start; index < pieces.size(); ++index) {
        const double amount = intersection::windowVolume(pieces[index].window, cube);
        if (!std::isfinite(amount) || amount < -roundoff) {
            pieces.resize(start);
            return false;
        }
        if (amount > 0.) {
            total += amount;
            if (next != index) {
                pieces[next] = std::move(pieces[index]);
            }
            ++next;
        }
    }
    if (!(std::abs(total - expected) <= 1.e-9 * volume)) {
        pieces.resize(start);
        return false;
    }
    pieces.resize(next);
    return true;
}

} // namespace derivean::world
