#include "mantle-circulation/fn/MantleCirculation.hpp"

#include "mantle-circulation/fn/CirculationBalance.hpp"
#include "mantle-circulation/fn/FaceNormalStencil.hpp"
#include "mantle-circulation/schema/CirculationScale.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::simulation::planet {
namespace {

bool validInputs(const world::WorldGrid& grid, std::span<const MantleResponse> responses) {
    const auto& radii = grid.sphericalRadiiMeters;
    const auto columns = grid.totalCellCount;
    if (grid.panelWidth == 0 || grid.panelWidth > world::planetPanelWidth || grid.transitionIntervals == 0 ||
        columns != world::surfaceCellCount(grid.panelWidth) || grid.cellDirections.size() != columns ||
        grid.cellAreasSquareMeters.size() != columns || grid.cellPolygonCornerDirections.size() != columns ||
        radii.size() < 3 || radii[radii.size() - 2] != grid.planetRadiusMeters ||
        radii.back() != grid.outerRadiusMeters || responses.size() != (radii.size() - 2) * columns) {
        return false;
    }
    double previousRadius = 0.;
    for (double radius : radii) {
        if (!(radius > previousRadius) || !std::isfinite(radius)) {
            return false;
        }
        previousRadius = radius;
    }
    for (std::size_t cell = 0; cell < columns; ++cell) {
        const double area = grid.cellAreasSquareMeters[cell];
        const double squaredLength = world::computeVectorLengthSquared(grid.cellDirections[cell]);
        if (!(area > 0.) || !std::isfinite(area) || !(std::abs(squaredLength - 1.) <= world::projectionRoundoff)) {
            return false;
        }
    }
    return std::ranges::all_of(responses, [](const MantleResponse& response) {
        return response.densityKilogramsPerCubicMeter > 0. && std::isfinite(response.densityKilogramsPerCubicMeter) &&
               response.dynamicViscosityPascalSeconds > 0. && std::isfinite(response.dynamicViscosityPascalSeconds) &&
               std::isfinite(response.buoyancyMetersPerSecondSquared) && std::isfinite(response.expansivityPerKelvin);
    });
}

double radialArea(const world::WorldGrid& grid, std::size_t cell, double radiusMeters) {
    const double ratio = radiusMeters / grid.planetRadiusMeters;
    return grid.cellAreasSquareMeters[cell] * ratio * ratio;
}

// Reference overturn on a spherical square of solid angle 4 pi / N.
// For panel half-angle a, spherical excess gives Omega = 4 asin(sin² a).
// Opposite cell centres span a normal chord 2 sin a, and the shared arc
// subtends 2 atan(sin a). Only the drag scale uses this equivalent square.
CirculationScale circulationScale(std::uint32_t columns) {
    const double quarter = std::numbers::pi / columns;
    const double halfChord = std::sqrt(std::sin(quarter));
    return {quarter, 2. * halfChord, 2. * std::atan(halfChord)};
}

double sideAreaFactor(const std::vector<double>& radii, std::size_t layer) {
    return std::midpoint(radii[layer], radii[layer + 1]) * (radii[layer + 1] - radii[layer]);
}

void transfer(MantleMotion& first, unsigned side, MantleMotion& second, unsigned opposite, double rate) {
    first.outwardVolumeRateCubicMetersPerSecond[side] += rate;
    second.outwardVolumeRateCubicMetersPerSecond[opposite] -= rate;
}

bool circulateBetweenColumns(const world::WorldGrid& grid, std::span<const MantleResponse> responses,
                             std::span<MantleMotion> motions, std::uint32_t cell, std::uint32_t neighbor,
                             const world::FacePart& face, const CirculationScale& scale) {
    const auto& radii = grid.sphericalRadiiMeters;
    const auto layers = radii.size() - 2;
    const auto columns = grid.totalCellCount;
    // The same plane through the origin cuts every layer. Use perpendicular
    // distances to that plane even on skew cells and rotated panel joins.
    const auto normal = world::scaleVector(face.outwardAreaVectorSquareMeters, 1. / face.areaSquareMeters);
    const auto firstStencil = faceNormalStencil(grid, cell, face.side);
    const auto secondStencil = faceNormalStencil(grid, neighbor, face.neighborSide);
    const auto projection = [&](std::uint32_t column) {
        return world::computeDotProduct(normal, grid.cellDirections[column]);
    };
    const double firstProjection = -sampleFaceNormal(firstStencil, projection);
    const double secondProjection = sampleFaceNormal(secondStencil, projection);
    if (!(firstProjection > 0. && secondProjection > 0.)) {
        return false;
    }
    const double edgeAngle = face.areaSquareMeters / sideAreaFactor(radii, 0);
    // Express the reference pressure loss per normal distance and per
    // unit edge width. For separation d and width w relative to the square,
    // a leg loses d (R Q/w + K Q|Q|/w²). This removes the panel metric
    // from mobility while keeping the actual pressure and volume rate.
    const double separation = (firstProjection + secondProjection) / scale.centerChord;
    const double widthRatio = edgeAngle / scale.edgeAngle;
    const auto upwardLeg = [&](const FaceNormalStencil& stencil, std::size_t layer) {
        const double lowerLength = 0.5 * (radii[layer] - radii[layer - 1]);
        const double upperLength = 0.5 * (radii[layer + 1] - radii[layer]);
        const auto offset = (layer - 1) * columns;
        const auto head = [&](std::uint32_t column) {
            const auto& lower = responses[offset + column];
            const auto& upper = responses[offset + columns + column];
            return lower.densityKilogramsPerCubicMeter * lower.buoyancyMetersPerSecondSquared * lowerLength +
                   upper.densityKilogramsPerCubicMeter * upper.buoyancyMetersPerSecondSquared * upperLength;
        };
        const double area = scale.quarterSolidAngle * radii[layer] * radii[layer];
        const auto index = offset + stencil.center;
        auto leg = circulationLeg(responses[index], responses[index + columns], lowerLength, upperLength,
                                  area * widthRatio, std::sqrt(area), sampleFaceNormal(stencil, head));
        leg.viscousPascalsPerVolumeRate *= separation;
        leg.inertialPascalsPerSquaredVolumeRate *= separation;
        return leg;
    };
    const auto lateralLeg = [&](std::size_t layer) {
        const auto offset = layer * columns;
        const double radius = std::midpoint(radii[layer], radii[layer + 1]);
        // Interior sides serve two loops. Resolve shear across the narrower dimension.
        const double shares = layer == 0 || layer + 1 == layers ? 1. : 2.;
        const double height = (radii[layer + 1] - radii[layer]) / shares;
        const double width = edgeAngle * radius;
        return circulationLeg(responses[offset + cell], responses[offset + neighbor], radius * firstProjection,
                              radius * secondProjection, height * width, std::min(height, scale.edgeAngle * radius),
                              0.);
    };
    auto bottom = lateralLeg(0);
    for (std::size_t layer = 1; layer < layers; ++layer) {
        const auto top = lateralLeg(layer);
        auto down = upwardLeg(secondStencil, layer);
        down.buoyancyHeadPascals = -down.buoyancyHeadPascals;
        const auto balance = balanceCirculation({upwardLeg(firstStencil, layer), top, down, bottom});
        if (!balance) {
            return false;
        }
        const double rate = balance->volumeRateCubicMetersPerSecond;
        const auto first = layer * columns + cell;
        const auto second = layer * columns + neighbor;
        transfer(motions[first - columns], 5, motions[first], 4, rate);
        transfer(motions[first], face.side, motions[second], face.neighborSide, rate);
        transfer(motions[second], 4, motions[second - columns], 5, rate);
        transfer(motions[second - columns], face.neighborSide, motions[first - columns], face.side, rate);
        bottom = top;
    }
    return true;
}

bool reconstructColumn(const world::WorldGrid& grid, std::span<MantleMotion> motions, std::uint32_t cell,
                       std::span<const world::FacePart> faces) {
    const auto& radii = grid.sphericalRadiiMeters;
    const auto radial = grid.cellDirections[cell];
    std::array<double, 4> inverseAngles{};
    std::array<world::Vector3Double, 4> normals{};
    for (unsigned side = 0; side < normals.size(); ++side) {
        const auto& face = faces[side];
        inverseAngles[side] = sideAreaFactor(radii, 0) / face.areaSquareMeters;
        normals[side] = world::scaleVector(face.outwardAreaVectorSquareMeters, 1. / face.areaSquareMeters);
    }
    // Opposite normals bisect at the equiangular cell centre. Invert their
    // two independent projections in the tangent plane, which can be skew.
    const auto across = world::normalizeVector(world::subtractVectors(normals[1], normals[0]));
    const auto up = world::normalizeVector(world::subtractVectors(normals[3], normals[2]));
    const auto acrossDual = world::computeCrossProduct(up, radial);
    const auto upDual = world::computeCrossProduct(radial, across);
    const double determinant = world::computeDotProduct(across, acrossDual);
    for (std::size_t layer = 0; layer < radii.size() - 2; ++layer) {
        auto& motion = motions[layer * grid.totalCellCount + cell];
        const auto& rates = motion.outwardVolumeRateCubicMetersPerSecond;
        const auto component = [&](unsigned side) {
            return rates[side + 1] * inverseAngles[side + 1] - rates[side] * inverseAngles[side];
        };
        const auto tangent =
            world::addVectors(world::scaleVector(acrossDual, component(0)), world::scaleVector(upDual, component(2)));
        const double outward = 0.5 * (rates[5] / radialArea(grid, cell, radii[layer + 1]) -
                                      rates[4] / radialArea(grid, cell, radii[layer]));
        motion.velocityMetersPerSecond =
            world::addVectors(world::scaleVector(radial, outward),
                              world::scaleVector(tangent, 0.5 / (determinant * sideAreaFactor(radii, layer))));
        if (!std::isfinite(world::computeVectorLengthSquared(motion.velocityMetersPerSecond))) {
            return false;
        }
    }
    return true;
}

} // namespace

std::optional<std::vector<MantleMotion>> mantleCirculation(const world::WorldGrid& grid,
                                                           std::span<const MantleResponse> responses) {
    if (!validInputs(grid, responses)) {
        return {};
    }
    std::vector<MantleMotion> motions(responses.size());
    const auto scale = circulationScale(grid.totalCellCount);
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        const auto faces = world::faceParts(grid, {}, world::columnAddress(grid, grid.transitionIntervals, cell));
        if (faces.size() != 6) {
            return {};
        }
        for (unsigned side = 0; side < 4; ++side) {
            const auto& face = faces[side];
            if (face.side != side || !face.neighbor || face.neighborSide >= 4) {
                return {};
            }
            const auto& address = *face.neighbor;
            const auto neighbor = world::surfaceIndex(grid.panelWidth, address.block, address.root[0], address.root[1]);
            if (neighbor > cell && !circulateBetweenColumns(grid, responses, motions, cell, neighbor, face, scale)) {
                return {};
            }
        }
        // Every lower-numbered neighbor already contributed its tubes.
        if (!reconstructColumn(grid, motions, cell, faces)) {
            return {};
        }
    }
    return motions;
}

} // namespace derivean::simulation::planet
