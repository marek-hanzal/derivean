#include "buoyancy-spectrum/fn/BuoyancyOperator.hpp"

#include "free-surface/fn/SurfaceInputs.hpp"
#include "mantle-circulation/fn/FaceNormalStencil.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace derivean::simulation::planet {
namespace {

using FluxRow = std::vector<std::pair<std::uint32_t, double>>;

void accumulate(FluxRow& row, std::uint32_t column, double flux) {
    for (auto& [index, sum] : row) {
        if (column == index) {
            sum += flux;
            return;
        }
    }
    row.emplace_back(column, flux);
}

// Bonaventura & Della Rocca (2018), equations 17, 18a and 21. Reconstruct
// both samples on the same normal as the pressure drop, then integrate
// one flux with opposite signs. The two factors of radius cancel in
// arc length / projected distance. A transverse sample can have either sign.
bool addFace(const world::WorldGrid& grid, const MantleEdge& edge, std::span<FluxRow> rows) {
    const auto& corners = grid.cellPolygonCornerDirections[edge.first];
    const auto start = surfaceStartCorner[edge.firstSide];
    const auto chord = world::subtractVectors(corners[(start + 1) % 4], corners[start]);
    const double arc = 2. * std::asin(0.5 * world::computeVectorLength(chord));
    const auto normal = world::normalizeVector(world::computeCrossProduct(chord, corners[start]));
    const auto projection = [&](std::uint32_t cell) {
        return world::computeDotProduct(normal, grid.cellDirections[cell]);
    };
    const auto first = faceNormalStencil(grid, edge.first, edge.firstSide);
    const auto second = faceNormalStencil(grid, edge.second, edge.secondSide);
    const double inward = -sampleFaceNormal(first, projection);
    const double outward = sampleFaceNormal(second, projection);
    if (!positiveFinite(inward) || !positiveFinite(outward) || !positiveFinite(arc)) {
        return false;
    }
    const auto contribute = [&](std::uint32_t column, double flux) {
        // Form the diagonal from differences after merging common columns.
        if (column != edge.first) {
            accumulate(rows[edge.first], column, flux);
        }
        if (column != edge.second) {
            accumulate(rows[edge.second], column, -flux);
        }
    };
    const auto sample = [&](const FaceNormalStencil& stencil, double factor) {
        contribute(stencil.center, factor * (1. - stencil.firstWeight - stencil.secondWeight));
        contribute(stencil.first, factor * stencil.firstWeight);
        contribute(stencil.second, factor * stencil.secondWeight);
    };
    const double metric = arc / (inward + outward);
    sample(first, metric);
    sample(second, -metric);
    return true;
}

bool appendRow(BuoyancyOperator& result, const FluxRow& row, std::uint32_t cell, double inverseSolidAngle) {
    const auto start = result.weights.size();
    result.indices.push_back(cell);
    result.weights.push_back(0.);
    double diagonal{};
    double magnitude{};
    for (const auto& [column, flux] : row) {
        if (flux == 0.) {
            continue;
        }
        const double weight = flux * inverseSolidAngle;
        result.indices.push_back(column);
        result.weights.push_back(weight);
        diagonal -= weight;
        magnitude = std::nextafter(magnitude + std::abs(weight), std::numeric_limits<double>::infinity());
    }
    // At a largest component of any eigenvector, |lambda| cannot exceed
    // this absolute row sum. Round each addition outwards, including the
    // diagonal. The bound also covers a nonsymmetric face reconstruction.
    magnitude = std::nextafter(magnitude + diagonal, std::numeric_limits<double>::infinity());
    if (!positiveFinite(diagonal) || !positiveFinite(magnitude)) {
        return false;
    }
    result.weights[start] = diagonal;
    result.starts.push_back(static_cast<std::uint32_t>(result.weights.size()));
    result.bound = std::max(result.bound, magnitude);
    return true;
}

} // namespace

std::optional<BuoyancyOperator> buildBuoyancyOperator(const world::WorldGrid& grid, std::span<const MantleEdge> edges) {
    const auto count = grid.totalCellCount;
    if (!grid.panelWidth || grid.panelWidth > world::planetPanelWidth ||
        count != world::surfaceCellCount(grid.panelWidth) || grid.cellDirections.size() != count ||
        grid.cellPolygonCornerDirections.size() != count || grid.cellAreasSquareMeters.size() != count ||
        !positiveFinite(grid.planetRadiusMeters) || edges.size() != 2 * count) {
        return {};
    }
    std::vector<FluxRow> rows(count);
    for (std::size_t index = 0; index < edges.size(); ++index) {
        if (!validSurfaceEdge(grid, edges, index) || !addFace(grid, edges[index], rows)) {
            return {};
        }
    }
    // Two three-point samples per face enter two rows. Include each diagonal.
    static_assert(world::planetSurfaceCellCount <= std::numeric_limits<std::uint32_t>::max() / (1 + 2 * 6 * 2));
    BuoyancyOperator result;
    result.starts.reserve(count + 1);
    result.starts.push_back(0);
    std::size_t entries = count;
    for (const auto& row : rows) {
        entries += row.size();
    }
    result.indices.reserve(entries);
    result.weights.reserve(entries);
    const double radiusSquared = grid.planetRadiusMeters * grid.planetRadiusMeters;
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        const double area = grid.cellAreasSquareMeters[cell];
        if (!positiveFinite(area) || !appendRow(result, rows[cell], cell, radiusSquared / area)) {
            return {};
        }
    }
    for (double& weight : result.weights) {
        weight = -2. * (weight / result.bound);
    }
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        result.weights[result.starts[cell]] += 1.;
    }
    return result;
}

} // namespace derivean::simulation::planet
