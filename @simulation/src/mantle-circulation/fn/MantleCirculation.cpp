#include "mantle-circulation/fn/MantleCirculation.hpp"

#include "mantle-circulation/fn/CirculationBalance.hpp"
#include "mantle-circulation/fn/CirculationGeometry.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {
namespace {

bool validResponses(std::span<const MantleResponse> responses) {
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

void transfer(MantleMotion& first, unsigned side, MantleMotion& second, unsigned opposite, double rate) {
    first.outwardVolumeRateCubicMetersPerSecond[side] += rate;
    second.outwardVolumeRateCubicMetersPerSecond[opposite] -= rate;
}

bool circulateBetweenColumns(const CirculationEdge& edge, std::span<const CirculationLayer> layers, std::size_t columns,
                             std::span<const MantleResponse> responses, const auto& recordRate) {
    const auto upwardLeg = [&](const FaceNormalStencil& stencil, std::size_t layer) {
        const double lowerLength = layers[layer - 1].halfThicknessMeters;
        const double upperLength = layers[layer].halfThicknessMeters;
        const auto offset = (layer - 1) * columns;
        const auto head = [&](std::uint32_t column) {
            const auto& lower = responses[offset + column];
            const auto& upper = responses[offset + columns + column];
            return lower.densityKilogramsPerCubicMeter * lower.buoyancyMetersPerSecondSquared * lowerLength +
                   upper.densityKilogramsPerCubicMeter * upper.buoyancyMetersPerSecondSquared * upperLength;
        };
        const auto index = offset + stencil.center;
        auto leg = circulationLeg(responses[index], responses[index + columns], lowerLength, upperLength,
                                  layers[layer].innerQuarterAreaSquareMeters * edge.widthRatio,
                                  layers[layer].radialShearLengthMeters, sampleFaceNormal(stencil, head));
        leg.viscousPascalsPerVolumeRate *= edge.separation;
        leg.inertialPascalsPerSquaredVolumeRate *= edge.separation;
        return leg;
    };
    const auto lateralLeg = [&](std::size_t layer) {
        const auto offset = layer * columns;
        const double radius = layers[layer].midpointRadiusMeters;
        const double width = edge.edgeAngle * radius;
        return circulationLeg(responses[offset + edge.first.center], responses[offset + edge.second.center],
                              radius * edge.firstProjection, radius * edge.secondProjection,
                              layers[layer].lateralHeightMeters * width, layers[layer].lateralShearLengthMeters, 0.);
    };
    auto bottom = lateralLeg(0);
    for (std::size_t layer = 1; layer < layers.size(); ++layer) {
        const auto top = lateralLeg(layer);
        auto down = upwardLeg(edge.second, layer);
        down.buoyancyHeadPascals = -down.buoyancyHeadPascals;
        const auto balance = balanceCirculation({upwardLeg(edge.first, layer), top, down, bottom});
        if (!balance) {
            return false;
        }
        recordRate(layer, *balance);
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

std::shared_ptr<const MantleCirculationGeometry> prepareMantleCirculation(const world::WorldGrid& grid,
                                                                          std::span<const MantleEdge> edges) {
    if (!validCirculationGrid(grid) || edges.size() != 2 * grid.totalCellCount) {
        return {};
    }
    auto geometry = std::make_shared<MantleCirculationGeometry>();
    const auto scale = circulationScale(grid.totalCellCount);
    geometry->columns = grid.totalCellCount;
    geometry->layers = circulationLayers(grid, scale);
    geometry->edges.reserve(edges.size());
    const auto append = [&](const MantleEdge& edge, const CirculationEdge& prepared) {
        const auto index = geometry->edges.size();
        if (index >= edges.size() || edges[index].first != edge.first || edges[index].second != edge.second ||
            edges[index].firstSide != edge.firstSide || edges[index].secondSide != edge.secondSide) {
            return false;
        }
        geometry->edges.push_back(prepared);
        return true;
    };
    if (!visitCirculationEdges(grid, scale, append,
                               [](auto, const auto&) {
                                   return true;
                               }) ||
        geometry->edges.size() != edges.size()) {
        return {};
    }
    return geometry;
}

bool mantleLoopRates(const MantleCirculationGeometry& geometry, std::span<const MantleResponse> responses,
                     std::span<double> volumeRatesCubicMetersPerSecond,
                     std::span<double> upperResistancePascalsPerVolumeRate) {
    const auto edgeCount = geometry.edges.size();
    if (geometry.columns == 0 || geometry.layers.size() < 2 ||
        (!upperResistancePascalsPerVolumeRate.empty() && upperResistancePascalsPerVolumeRate.size() != edgeCount) ||
        edgeCount != 2 * geometry.columns || responses.size() != geometry.layers.size() * geometry.columns ||
        volumeRatesCubicMetersPerSecond.size() != (geometry.layers.size() - 1) * edgeCount ||
        !validResponses(responses)) {
        return false;
    }
    for (std::size_t index = 0; index < edgeCount; ++index) {
        const auto store = [&](std::size_t layer, const CirculationBalance& balance) {
            volumeRatesCubicMetersPerSecond[(layer - 1) * edgeCount + index] = balance.volumeRateCubicMetersPerSecond;
            if (layer + 1 == geometry.layers.size() && !upperResistancePascalsPerVolumeRate.empty()) {
                upperResistancePascalsPerVolumeRate[index] = balance.resistancePascalsPerVolumeRate;
            }
        };
        if (!circulateBetweenColumns(geometry.edges[index], geometry.layers, geometry.columns, responses, store)) {
            return false;
        }
    }
    return true;
}

std::optional<std::vector<MantleMotion>> mantleCirculation(const world::WorldGrid& grid,
                                                           std::span<const MantleResponse> responses) {
    if (!validCirculationGrid(grid) ||
        responses.size() != (grid.sphericalRadiiMeters.size() - 2) * grid.totalCellCount ||
        !validResponses(responses)) {
        return {};
    }
    std::vector<MantleMotion> motions(responses.size());
    const auto columns = grid.totalCellCount;
    const auto scale = circulationScale(columns);
    const auto layers = circulationLayers(grid, scale);
    const auto accumulate = [&](const MantleEdge& edge, const CirculationEdge& prepared) {
        const auto transferAroundLoop = [&](std::size_t layer, const CirculationBalance& balance) {
            const double rate = balance.volumeRateCubicMetersPerSecond;
            const auto first = layer * columns + edge.first;
            const auto second = layer * columns + edge.second;
            transfer(motions[first - columns], 5, motions[first], 4, rate);
            transfer(motions[first], edge.firstSide, motions[second], edge.secondSide, rate);
            transfer(motions[second], 4, motions[second - columns], 5, rate);
            transfer(motions[second - columns], edge.secondSide, motions[first - columns], edge.firstSide, rate);
        };
        return circulateBetweenColumns(prepared, layers, columns, responses, transferAroundLoop);
    };
    const auto finish = [&](std::uint32_t cell, std::span<const world::FacePart> faces) {
        return reconstructColumn(grid, motions, cell, faces);
    };
    if (!visitCirculationEdges(grid, scale, accumulate, finish)) {
        return {};
    }
    return motions;
}

} // namespace derivean::simulation::planet
