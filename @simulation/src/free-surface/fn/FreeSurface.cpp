#include "free-surface/fn/FreeSurface.hpp"

#include "free-surface/schema/SurfaceExchange.hpp"
#include "mantle-circulation/fn/FaceNormalStencil.hpp"
#include "world-volume/fn/SectorVolume.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <vector>

namespace derivean::simulation::planet {
namespace {

bool positiveFinite(double value) {
    return value > 0. && std::isfinite(value);
}

// Eksinchol, Rudge & Maclennan (2019), Appendix A, vertical velocity for
// unit surface speed at depth z is (1 + k z) exp(-k z). Project the body
// force onto that mode by virtual work. Divide by rho g to express the
// normal load in metres. The Boussinesq buoyancy already includes gravity.
double remainingDepthMeters(double depthMeters, double waveNumberPerMeter) {
    const double scaledDepth = waveNumberPerMeter * depthMeters;
    return (2. + scaledDepth) * std::exp(-scaledDepth) / waveNumberPerMeter;
}

bool pressureHeads(const world::WorldGrid& grid, std::span<const MantleResponse> responses,
                   std::span<const double> heightMeters, double gravityMetersPerSecondSquared,
                   double waveNumberPerMeter, std::span<SurfaceExchange> columns) {
    const auto& radii = grid.sphericalRadiiMeters;
    const auto radius = grid.planetRadiusMeters;
    std::array<double, 4> weights{};
    if (radii.size() != weights.size() + 2 || radii[weights.size()] != radius ||
        radii.back() != grid.outerRadiusMeters || responses.size() != weights.size() * columns.size()) {
        return false;
    }
    double previousRadius = 0.;
    for (double boundary : radii) {
        if (!(boundary > previousRadius) || !std::isfinite(boundary)) {
            return false;
        }
        previousRadius = boundary;
    }
    double deeper = remainingDepthMeters(radius - radii.front(), waveNumberPerMeter);
    for (unsigned layer = 0; layer < weights.size(); ++layer) {
        const double shallower = remainingDepthMeters(radius - radii[layer + 1], waveNumberPerMeter);
        weights[layer] = (shallower - deeper) / gravityMetersPerSecondSquared;
        deeper = shallower;
    }
    for (std::size_t cell = 0; cell < columns.size(); ++cell) {
        if (!positiveFinite(grid.cellAreasSquareMeters[cell]) ||
            !(radius + heightMeters[cell] > radii[weights.size() - 1] && radius + heightMeters[cell] < radii.back())) {
            return false;
        }
        double support = 0.;
        for (unsigned layer = 0; layer < weights.size(); ++layer) {
            const auto& response = responses[layer * columns.size() + cell];
            if (!positiveFinite(response.dynamicViscosityPascalSeconds)) {
                return false;
            }
            support += weights[layer] * response.buoyancyMetersPerSecondSquared;
        }
        columns[cell].excessHeadMeters = heightMeters[cell] - support;
        if (!std::isfinite(columns[cell].excessHeadMeters)) {
            return false;
        }
    }
    return true;
}

// The same face-normal reconstruction as for closed circulation. Taking
// centre differences directly would drive spurious flow along panel seams.
std::optional<double> normalDifference(const world::WorldGrid& grid, const MantleEdge& edge,
                                       std::span<const SurfaceExchange> columns) {
    constexpr std::array<unsigned, 4> startCorner{3, 1, 0, 2};
    const auto& corners = grid.cellPolygonCornerDirections[edge.first];
    const auto start = startCorner[edge.firstSide];
    const auto& opposite = grid.cellPolygonCornerDirections[edge.second];
    const auto reverse = startCorner[edge.secondSide];
    // Panel corner coordinates are shared exactly, including on rotated joins.
    const auto samePoint = [](const auto& first, const auto& second) {
        return first.coordinateX == second.coordinateX && first.coordinateY == second.coordinateY &&
               first.coordinateZ == second.coordinateZ;
    };
    if (!samePoint(corners[start], opposite[(reverse + 1) % 4]) ||
        !samePoint(corners[(start + 1) % 4], opposite[reverse])) {
        return {};
    }
    const auto chord = world::subtractVectors(corners[(start + 1) % 4], corners[start]);
    const auto normal = world::normalizeVector(world::computeCrossProduct(chord, corners[start]));
    const auto first = faceNormalStencil(grid, edge.first, edge.firstSide);
    const auto second = faceNormalStencil(grid, edge.second, edge.secondSide);
    const auto projection = [&](std::uint32_t cell) {
        return world::computeDotProduct(normal, grid.cellDirections[cell]);
    };
    const auto head = [&](std::uint32_t cell) {
        return columns[cell].excessHeadMeters;
    };
    const double distance = sampleFaceNormal(second, projection) - sampleFaceNormal(first, projection);
    const double width = 2. * std::asin(0.5 * world::computeVectorLength(chord));
    if (!positiveFinite(distance) || !positiveFinite(width)) {
        return {};
    }
    return (sampleFaceNormal(first, head) - sampleFaceNormal(second, head)) * (width / distance);
}

void recordRequest(SurfaceExchange& column, double neighborHeadMeters, double outwardKilograms) {
    const double drop = column.excessHeadMeters - neighborHeadMeters;
    column.maximumFallMeters = std::max(column.maximumFallMeters, 0.5 * drop);
    column.maximumRiseMeters = std::max(column.maximumRiseMeters, -0.5 * drop);
    column.outgoingKilograms += std::max(0., outwardKilograms);
    column.incomingKilograms += std::max(0., -outwardKilograms);
}

// Limit each direction separately. Even if all opposing requests disappear
// during settlement, no column goes past the midpoint towards the most
// extreme neighbouring head. Use the actual sector, including for a fall.
bool limitRequests(SurfaceExchange& column, double heightMeters, double radius, double area, double density) {
    const double current = radius + heightMeters;
    const double angle = area / (radius * radius);
    const auto capacity = [&](double change) {
        return density * world::integratedVolumeCubicMeters(angle, current, current + change, change);
    };
    const double incoming = capacity(column.maximumRiseMeters);
    const double outgoing = -capacity(-std::min(column.maximumFallMeters, current));
    if (!std::isfinite(incoming) || !std::isfinite(outgoing) || !std::isfinite(column.incomingKilograms) ||
        !std::isfinite(column.outgoingKilograms)) {
        return false;
    }
    if (column.incomingKilograms > incoming) {
        column.incomingFraction = incoming / column.incomingKilograms;
    }
    if (column.outgoingKilograms > outgoing) {
        column.outgoingFraction = outgoing / column.outgoingKilograms;
    }
    return true;
}

} // namespace

bool freeSurfaceTransfer(const world::WorldGrid& grid, std::span<const MantleEdge> edges,
                         std::span<const MantleResponse> responses, std::span<const double> heightMeters,
                         double densityKilogramsPerCubicMeter, double gravityMetersPerSecondSquared, double seconds,
                         std::span<double> signedMassKilograms) {
    const auto count = grid.totalCellCount;
    const auto radius = grid.planetRadiusMeters;
    if (!grid.panelWidth || grid.panelWidth > world::planetPanelWidth ||
        count != world::surfaceCellCount(grid.panelWidth) || grid.cellDirections.size() != count ||
        grid.cellPolygonCornerDirections.size() != count || grid.cellAreasSquareMeters.size() != count ||
        heightMeters.size() != count || edges.size() != 2 * count || signedMassKilograms.size() != edges.size() ||
        !positiveFinite(densityKilogramsPerCubicMeter) || !positiveFinite(gravityMetersPerSecondSquared) ||
        !positiveFinite(radius) || !(seconds >= 0.) || !std::isfinite(seconds)) {
        return false;
    }

    // One representative cosine, four equatorial samples per wavelength.
    // Crameri et al. (2012), equations 9–11 and 23. Both top stocks
    // resist in series. Use only the gravity part of Singla, Gorce &
    // Falcon (2026), equation 1, for a minimum response time in melt.
    // The overdamped approximation omits inertial oscillations.
    const double waveNumber = grid.panelWidth / radius;
    const double spacing = std::numbers::pi / (2. * waveNumber);
    const double gravityTime = 1. / std::sqrt(gravityMetersPerSecondSquared * waveNumber);
    const double resistance = waveNumber / (densityKilogramsPerCubicMeter * gravityMetersPerSecondSquared);
    const double referenceMassPerMeter = densityKilogramsPerCubicMeter * spacing * spacing;
    if (!positiveFinite(gravityTime) || !positiveFinite(resistance) || !positiveFinite(referenceMassPerMeter)) {
        return false;
    }
    std::vector<SurfaceExchange> columns(count);
    if (!pressureHeads(grid, responses, heightMeters, gravityMetersPerSecondSquared, waveNumber, columns)) {
        return false;
    }

    const auto surface = responses.last(count);
    std::uint32_t nextSide = 0;
    for (std::size_t index = 0; index < edges.size(); ++index) {
        const auto& edge = edges[index];
        if (edge.first >= edge.second || edge.second >= count || edge.firstSide >= 4 || edge.secondSide >= 4 ||
            4 * edge.first + edge.firstSide < nextSide) {
            return false;
        }
        nextSide = 4 * edge.first + edge.firstSide + 1;
        const double viscositySum =
            surface[edge.first].dynamicViscosityPascalSeconds + surface[edge.second].dynamicViscosityPascalSeconds;
        const double relaxation = std::max(gravityTime, resistance * viscositySum);
        const auto difference = normalDifference(grid, edge, columns);
        if (!difference || !positiveFinite(relaxation)) {
            return false;
        }
        // The two aligned neighbours contribute twice the cosine amplitude.
        // On a square a checkerboard contributes eight times. Allow another
        // factor of two for the equiangular metric, then check local bounds.
        // For panel tangents x,y in [-1,1], the inverse metric in the
        // first angular direction is (1+x²+y²)/(1+x²), at most two.
        const double fraction = std::min(-0.5 * std::expm1(-seconds / relaxation), 1. / 16.);
        const double request = fraction * referenceMassPerMeter * *difference;
        if (!std::isfinite(request)) {
            return false;
        }
        signedMassKilograms[index] = request;
        auto& first = columns[edge.first];
        auto& second = columns[edge.second];
        recordRequest(first, second.excessHeadMeters, request);
        recordRequest(second, first.excessHeadMeters, -request);
    }
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        if (!limitRequests(columns[cell], heightMeters[cell], radius, grid.cellAreasSquareMeters[cell],
                           densityKilogramsPerCubicMeter)) {
            return false;
        }
    }
    for (std::size_t index = 0; index < edges.size(); ++index) {
        const auto& first = columns[edges[index].first];
        const auto& second = columns[edges[index].second];
        auto& request = signedMassKilograms[index];
        request *= request > 0. ? std::min(first.outgoingFraction, second.incomingFraction)
                                : std::min(second.outgoingFraction, first.incomingFraction);
    }
    return true;
}

std::optional<double> surfaceHeightMeters(double referenceRadiusMeters, double cellAreaSquareMeters,
                                          double densityKilogramsPerCubicMeter, double massChangeKilograms) {
    if (!positiveFinite(referenceRadiusMeters) || !positiveFinite(cellAreaSquareMeters) ||
        !positiveFinite(densityKilogramsPerCubicMeter) || !std::isfinite(massChangeKilograms)) {
        return {};
    }
    // Factor (r/R)^3 - 1. Never subtract two radii that round to the same value.
    const double thickness = massChangeKilograms / densityKilogramsPerCubicMeter / cellAreaSquareMeters;
    const double volumeRatio = 1. + 3. * thickness / referenceRadiusMeters;
    if (!positiveFinite(volumeRatio)) {
        return {};
    }
    const double ratio = std::cbrt(volumeRatio);
    return 3. * thickness / (1. + ratio * (1. + ratio));
}

} // namespace derivean::simulation::planet
