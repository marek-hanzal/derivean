#include "world-terrain-base/fn/TerrainBase.hpp"

#include "world-grid/fn/Panel.hpp"
#include "world-terrain-base/fn/InteriorBubble.hpp"
#include "world-terrain-base/schema/TerrainStencil.hpp"
#include "world-volume/fn/Quadrature.hpp"

namespace derivean::world {
namespace {

static_assert(planetSurfaceCellCount + 2 < std::numeric_limits<std::uint16_t>::max());

// Give all incident panels the same integer lattice key, including reversed edges and triple corners.
std::uint32_t cornerKey(std::uint32_t width, std::uint32_t cell, unsigned corner) {
    const auto column = cell % width + corner % 2;
    const auto row = cell / width % width + corner / 2;
    const auto point = orientVector(cell / (width * width), 2. * column - width, 2. * row - width, width);
    const auto panel = dominantPanel(point);
    const auto axes = frameAxes(panel);
    const auto index = [&](int axis) {
        return static_cast<std::uint32_t>((projectAxis(point, axis) + width) * .5);
    };
    return surfaceIndex(width + 1, panel, index(axes[0]), index(axes[1]));
}

// The centroid of an incident cell is the area mean of its unit normal. Equal weights bias
// smooth slopes across panel seams. Remove the mean tangential offset by the smallest weight
// change (Boyd, EE263 lecture 8, slide 8-4). Centered columns keep the weight sum equal to one.
bool fitCorner(const WorldGrid& grid, Vector3Double direction, TerrainCorner& corner, unsigned count) {
    const Vector3Double axis = std::abs(direction.coordinateX) < std::abs(direction.coordinateY)
                                   ? Vector3Double{1., 0., 0.}
                                   : Vector3Double{0., 1., 0.};
    const auto horizontal = normalizeVector(computeCrossProduct(direction, axis));
    const auto vertical = computeCrossProduct(direction, horizontal);
    std::array<double, 4> across{}, up{};
    double meanAcross = 0., meanUp = 0.;
    const double equalWeight = 1. / count;
    for (unsigned index = 0; index < count; ++index) {
        const auto cell = corner.incidentCells[index];
        const double scale = grid.planetRadiusMeters * grid.planetRadiusMeters / grid.cellAreasSquareMeters[cell];
        const auto centroid = scaleVector(grid.cellNormalIntegrals[cell], scale);
        across[index] = computeDotProduct(centroid, horizontal);
        up[index] = computeDotProduct(centroid, vertical);
        meanAcross += equalWeight * across[index];
        meanUp += equalWeight * up[index];
    }
    double acrossSquared = 0., upSquared = 0., mixed = 0.;
    for (unsigned index = 0; index < count; ++index) {
        across[index] -= meanAcross;
        up[index] -= meanUp;
        acrossSquared += across[index] * across[index];
        upSquared += up[index] * up[index];
        mixed += across[index] * up[index];
    }
    const double determinant = acrossSquared * upSquared - mixed * mixed;
    if (!(determinant > 0.)) {
        return false;
    }
    const double horizontalFactor = (upSquared * meanAcross - mixed * meanUp) / determinant;
    const double verticalFactor = (acrossSquared * meanUp - mixed * meanAcross) / determinant;
    double firstWeight = 1.;
    for (unsigned index = 1; index < count; ++index) {
        const double weight = equalWeight - horizontalFactor * across[index] - verticalFactor * up[index];
        if (!(weight > 0.)) {
            return false;
        }
        corner.differenceWeights[index - 1] = weight;
        firstWeight -= weight;
    }
    if (count == 3) {
        corner.incidentCells[3] = corner.incidentCells[0];
    }
    return firstWeight > 0.;
}

bool connectCorners(const WorldGrid& grid, TerrainStencil& stencil) {
    const auto width = grid.panelWidth;
    const auto cornerCount = grid.totalCellCount + 2;
    constexpr auto missing = std::numeric_limits<std::uint16_t>::max();
    std::vector<std::uint16_t> lookup(surfaceCellCount(width + 1), missing);
    std::vector<unsigned> counts(cornerCount);
    std::vector<Vector3Double> directions(cornerCount);
    stencil.corners.reserve(cornerCount);
    stencil.cellCorners.resize(grid.totalCellCount);
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        if (!(grid.cellAreasSquareMeters[cell] > 0.) || !std::isfinite(grid.cellAreasSquareMeters[cell]) ||
            !(computeDotProduct(grid.cellDirections[cell], grid.cellNormalIntegrals[cell]) > 0.)) {
            return false;
        }
        for (unsigned corner = 0; corner < 4; ++corner) {
            auto& index = lookup[cornerKey(width, cell, corner)];
            // Grid polygons are cyclic, patches are row-major.
            constexpr std::array polygonIndex{0U, 1U, 3U, 2U};
            const auto direction = grid.cellPolygonCornerDirections[cell][polygonIndex[corner]];
            if (index == missing) {
                if (stencil.corners.size() >= cornerCount ||
                    !(std::abs(computeVectorLengthSquared(direction) - 1.) <= projectionRoundoff)) {
                    return false;
                }
                index = static_cast<std::uint16_t>(stencil.corners.size());
                directions[index] = direction;
                stencil.corners.emplace_back();
            }
            if (counts[index] >= 4 || !(computeVectorLengthSquared(subtractVectors(direction, directions[index])) <=
                                        projectionRoundoff * projectionRoundoff)) {
                return false;
            }
            stencil.cellCorners[cell][corner] = index;
            stencil.corners[index].incidentCells[counts[index]++] = static_cast<std::uint16_t>(cell);
        }
    }
    for (std::uint32_t index = 0; index < cornerCount; ++index) {
        if (counts[index] < 3 || !fitCorner(grid, directions[index], stencil.corners[index], counts[index])) {
            return false;
        }
    }
    return true;
}

// Integrate each bilinear basis function divided by the integral of the interior bubble
// (Barsukow et al., 2019, equations 4.9 and 4.19). All six panels share these ratios.
// The solid-angle Jacobian in panel angles is sec²(a) sec²(b) / |(tan(a), tan(b), 1)|³.
std::array<double, 4> correctionWeights(std::uint32_t width, std::uint32_t column, std::uint32_t row) {
    const double step = std::numbers::pi / (2. * width);
    const double left = (column - .5 * width) * step;
    const double bottom = (row - .5 * width) * step;
    std::array<double, 4> weights{};
    double bubble = 0.;
    // Six-point Gauss-Legendre (NIST DLMF §3.5(v)). A quartic bubble leaves order eight
    // for the angular metric. Halve the usual 1/6 radian subinterval to resolve broad cells.
    // Work in unit-cell coordinates. The common step squared cancels in the ratio.
    const auto segments = static_cast<unsigned>(std::ceil(12. * step));
    const double half = .5 / segments;
    const auto integrateFraction = [&](const auto& sample) {
        for (unsigned segment = 0; segment < segments; ++segment) {
            integrateSegment((2. * segment + 1.) * half, half, sample);
        }
    };
    integrateFraction([&](double across, double horizontalWeight) {
        const double horizontal = std::tan(left + step * across);
        integrateFraction([&](double up, double verticalWeight) {
            const double vertical = std::tan(bottom + step * up);
            const double squaredLength = 1. + horizontal * horizontal + vertical * vertical;
            const double weight = horizontalWeight * verticalWeight * (1. + horizontal * horizontal) *
                                  (1. + vertical * vertical) / (squaredLength * std::sqrt(squaredLength));
            bubble += weight * interiorBubble(across, up);
            for (unsigned corner = 0; corner < 4; ++corner) {
                weights[corner] += weight * (corner % 2 ? across : 1. - across) * (corner >= 2 ? up : 1. - up);
            }
        });
    });
    for (double& weight : weights) {
        weight /= bubble;
    }
    return weights;
}

} // namespace

std::shared_ptr<const TerrainStencil> buildTerrainStencil(const WorldGrid& grid) {
    const auto width = grid.panelWidth;
    const auto count = grid.totalCellCount;
    if (!width || width > planetPanelWidth || count != surfaceCellCount(width) || !(grid.planetRadiusMeters > 0.) ||
        !std::isfinite(grid.planetRadiusMeters) || grid.cellDirections.size() != count ||
        grid.cellNormalIntegrals.size() != count || grid.cellPolygonCornerDirections.size() != count ||
        grid.cellAreasSquareMeters.size() != count) {
        return {};
    }
    auto stencil = std::make_shared<TerrainStencil>();
    stencil->panelWidth = width;
    stencil->planetRadiusMeters = grid.planetRadiusMeters;
    if (!connectCorners(grid, *stencil)) {
        return {};
    }
    stencil->panelCorrectionWeights.reserve(width * width);
    for (std::uint32_t row = 0; row < width; ++row) {
        for (std::uint32_t column = 0; column < width; ++column) {
            stencil->panelCorrectionWeights.push_back(correctionWeights(width, column, row));
        }
    }
    return stencil;
}

} // namespace derivean::world
