#include "world-lava/fn/LavaRelief.hpp"

#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-lava-balance/fn/DistributeLava.hpp"
#include "world-lava/constant/LavaMesh.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <utility>

namespace derivean::world {
namespace {

// Cover the same panel and inverse-projection uncertainty as TerrainHeightRange.
constexpr double directionPadding = 8. * projectionRoundoff;

double peakMeters(const LavaLobe& lobe) noexcept {
    // Lambert azimuthal equal area (Snyder §24, 24-1). The reference area
    // element is s ds dφ in chord distance s, giving πr²/3 for unit peak.
    return (3. / std::numbers::pi) * lobe.volumeCubicMeters / (lobe.radiusMeters * lobe.radiusMeters);
}

std::span<const std::uint32_t> localLobes(const LavaRelief& relief, std::uint32_t cell) noexcept {
    if (relief.lobes.empty() || std::size_t{cell} + 1 >= relief.offsets.size()) {
        return {};
    }
    const auto offset = relief.offsets[cell];
    return std::span{relief.indices}.subspan(offset, relief.offsets[cell + 1] - offset);
}

void sampleLobes(const LavaRelief& relief, std::uint32_t cell, Vector3Double direction, double referenceRadiusMeters,
                 const auto& consume) noexcept {
    const double referenceSquared = referenceRadiusMeters * referenceRadiusMeters;
    for (const auto index : localLobes(relief, cell)) {
        const auto& lobe = relief.lobes[index];
        const auto difference = subtractVectors(lobe.direction, direction);
        const double distanceSquared = referenceSquared * computeVectorLengthSquared(difference);
        const double radiusSquared = lobe.radiusMeters * lobe.radiusMeters;
        if (distanceSquared < radiusSquared) {
            const double remaining = (radiusSquared - distanceSquared) / radiusSquared;
            consume(peakMeters(lobe) * remaining, remaining, difference, referenceSquared / radiusSquared);
        }
    }
}

bool reachesEdge(Vector3Double first, Vector3Double second, Vector3Double center, double reachSquared) noexcept {
    const auto normal = computeCrossProduct(first, subtractVectors(second, first));
    const auto offset = subtractVectors(center, first);
    const double height = computeDotProduct(offset, normal);
    const double normalSquared = computeVectorLengthSquared(normal);
    if (height * height > reachSquared * normalSquared) {
        return false;
    }
    const auto other = subtractVectors(center, second);
    if (std::min(computeVectorLengthSquared(offset), computeVectorLengthSquared(other)) <= reachSquared) {
        return true;
    }
    // A closer interior point must be the perpendicular foot on the minor arc.
    // The squared distance to its plane is chord² (1 - chord²/4).
    return computeDotProduct(offset, computeCrossProduct(normal, first)) >= 0. &&
           computeDotProduct(other, computeCrossProduct(normal, second)) <= 0. &&
           (reachSquared >= 2. || height * height <= reachSquared * (1. - .25 * reachSquared) * normalSquared);
}

// Consecutive stations usually share one material frame. A disk entirely
// inside the last cell needs neither another inverse chart nor a flood.
bool containsDisk(const std::array<Vector3Double, 4>& corners, Vector3Double center, double reachSquared) noexcept {
    for (unsigned edge = 0; edge < corners.size(); ++edge) {
        const auto first = corners[edge];
        const auto normal = computeCrossProduct(first, subtractVectors(corners[(edge + 1) % 4], first));
        const double height = computeDotProduct(subtractVectors(center, first), normal);
        if (height <= 0. || height * height <= reachSquared * computeVectorLengthSquared(normal)) {
            return false;
        }
    }
    return true;
}

void collectCells(const WorldGrid& grid, Vector3Double center, double reach, std::uint32_t index,
                  std::span<std::uint32_t> visited, std::vector<std::uint32_t>& cells) {
    if (!cells.empty() && containsDisk(grid.cellPolygonCornerDirections[cells.front()], center, reach * reach)) {
        cells.resize(1);
        return;
    }
    cells.clear();
    cells.push_back(locateSurfaceCell(grid, center));
    visited[cells.front()] = index;
    constexpr std::array sides{2U, 1U, 3U, 0U};
    for (std::size_t position = 0; position < cells.size(); ++position) {
        const auto cell = cells[position];
        const auto& corners = grid.cellPolygonCornerDirections[cell];
        for (unsigned edge = 0; edge < corners.size(); ++edge) {
            if (reachesEdge(corners[edge], corners[(edge + 1) % 4], center, reach * reach)) {
                const auto neighbor = surfaceNeighbors(grid, cell)[sides[edge]];
                if (visited[neighbor] != index) {
                    visited[neighbor] = index;
                    cells.push_back(neighbor);
                }
            }
        }
    }
}

} // namespace

LavaLobe lavaLobe(const MaterialFrame& frame, double referenceRadiusMeters, std::size_t station,
                  double volumeCubicMeters) noexcept {
    const auto& [transverse, strike, up] = frame.axes;
    if (station == 0) {
        return {up, firstLavaRadiusMeters, volumeCubicMeters};
    }
    if (station >= lavaStations) {
        return {};
    }
    const auto ring = (station - 1) / lavaSectors;
    const auto sector = (station - 1) % lavaSectors;
    const double radius = firstLavaRadiusMeters * (1U << ring);
    const double chord = radius / referenceRadiusMeters;
    if (!(chord > 0. && chord <= 2.)) {
        return {};
    }
    const double angle = (2. * std::numbers::pi / lavaSectors) * sector;
    const auto tangent = addVectors(scaleVector(transverse, std::cos(angle)), scaleVector(strike, std::sin(angle)));
    const double cosine = 1. - .5 * chord * chord;
    const double sine = chord * std::sqrt(1. - .25 * chord * chord);
    return {normalizeVector(addVectors(scaleVector(up, cosine), scaleVector(tangent, sine))), radius,
            volumeCubicMeters};
}

bool indexLava(LavaRelief& relief, const WorldGrid& grid, std::span<double> volumesCubicMeters) {
    const auto count = grid.totalCellCount;
    const auto radius = grid.planetRadiusMeters;
    constexpr auto missing = std::numeric_limits<std::uint32_t>::max();
    if (!grid.panelWidth || grid.panelWidth > planetPanelWidth || count != surfaceCellCount(grid.panelWidth) ||
        grid.cellPolygonCornerDirections.size() != count || grid.cellAreasSquareMeters.size() != count ||
        !(radius > 0.) || !std::isfinite(radius) || relief.lobes.size() > missing ||
        (volumesCubicMeters.size() != count && !(relief.lobes.empty() && volumesCubicMeters.empty()))) {
        return false;
    }

    std::vector<std::uint32_t> offsets(count + 1);
    std::vector<double> maximumThickness(count);
    if (relief.lobes.empty()) {
        relief.indices.clear();
        relief.offsets = std::move(offsets);
        relief.maximumThicknessMeters = std::move(maximumThickness);
        return true;
    }

    std::vector<double> volumes(volumesCubicMeters.begin(), volumesCubicMeters.end());
    std::vector<std::uint32_t> visited(count, missing), cells;
    std::vector<std::pair<std::uint32_t, std::uint32_t>> intersections;
    intersections.reserve(relief.lobes.size());
    for (std::uint32_t index = 0; index < relief.lobes.size(); ++index) {
        const auto& lobe = relief.lobes[index];
        if (!(std::abs(computeVectorLengthSquared(lobe.direction) - 1.) <= projectionRoundoff &&
              lobe.radiusMeters > 0. && lobe.radiusMeters <= 2. * radius && lobe.volumeCubicMeters >= 0. &&
              std::isfinite(peakMeters(lobe)))) {
            return false;
        }
        if (lobe.volumeCubicMeters == 0.) {
            continue;
        }
        collectCells(grid, lobe.direction, lobe.radiusMeters / radius + directionPadding, index, visited, cells);
        if (intersections.size() > missing - cells.size() || !distributeLavaVolume(grid, lobe, cells, volumes)) {
            return false;
        }
        for (const auto cell : cells) {
            intersections.emplace_back(cell, index);
            ++offsets[cell];
            maximumThickness[cell] += peakMeters(lobe);
            if (!std::isfinite(volumes[cell]) || !std::isfinite(maximumThickness[cell])) {
                return false;
            }
        }
    }
    // Fill backwards so the evaluation order matches the peak sum and is
    // identical in adjacent cells, including across panel seams.
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    relief.indices.resize(intersections.size());
    for (auto entry = intersections.rbegin(); entry != intersections.rend(); ++entry) {
        relief.indices[--offsets[entry->first]] = entry->second;
    }
    relief.offsets = std::move(offsets);
    relief.maximumThicknessMeters = std::move(maximumThickness);
    std::ranges::copy(volumes, volumesCubicMeters.begin());
    return true;
}

double lavaThicknessMeters(const LavaRelief& relief, std::uint32_t cell, Vector3Double direction,
                           double referenceRadiusMeters) noexcept {
    double thickness = 0.;
    sampleLobes(relief, cell, direction, referenceRadiusMeters,
                [&](double weight, double remaining, Vector3Double, double) {
                    thickness += weight * remaining;
                });
    return thickness;
}

Vector3Double lavaGradient(const LavaRelief& relief, std::uint32_t cell, Vector3Double direction,
                           double referenceRadiusMeters, double radiusMeters) noexcept {
    if (relief.lobes.empty()) {
        return {};
    }
    Vector3Double gradient{};
    sampleLobes(relief, cell, direction, referenceRadiusMeters,
                [&](double weight, double, Vector3Double difference, double squared) {
                    gradient = addVectors(gradient, scaleVector(difference, 4. * weight * squared));
                });
    // The derivative of position / |position| is its tangent projector
    // divided by the query radius. The reference radius only scales chords.
    return scaleVector(projectOntoTangentPlane(gradient, direction), 1. / radiusMeters);
}

bool excludesLava(const LavaRelief& relief, std::uint32_t cell, double referenceRadiusMeters,
                  const std::array<Vector3Double, 4>& corners) noexcept {
    const auto indices = localLobes(relief, cell);
    if (indices.empty()) {
        return true;
    }
    // A cap no wider than a hemisphere contains every normalized positive
    // combination of its corners. Enclose that cap by the same chord ball.
    const auto center =
        normalizeVector(addVectors(addVectors(corners[0], corners[1]), addVectors(corners[2], corners[3])));
    double squared = 0.;
    for (const auto corner : corners) {
        squared = std::max(squared, computeVectorLengthSquared(subtractVectors(center, corner)));
    }
    const double reach = std::sqrt(squared) + directionPadding;
    if (reach >= std::numbers::sqrt2) {
        return false;
    }
    for (const auto index : indices) {
        const auto& lobe = relief.lobes[index];
        const double limit = reach + lobe.radiusMeters / referenceRadiusMeters;
        if (computeVectorLengthSquared(subtractVectors(center, lobe.direction)) <= limit * limit) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::world
