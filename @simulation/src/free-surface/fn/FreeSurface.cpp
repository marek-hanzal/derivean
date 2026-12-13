#include "free-surface/fn/FreeSurface.hpp"

#include "free-surface/fn/SurfaceInputs.hpp"
#include "layered-relaxation/fn/LayeredMode.hpp"
#include "mantle-circulation/fn/FaceNormalStencil.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::planet {
namespace {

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
    std::array<double, surfaceLoadLayers> weights{};
    if (responses.size() != weights.size() * columns.size()) {
        return false;
    }
    double deeper = remainingDepthMeters(radius - radii.front(), waveNumberPerMeter);
    for (unsigned layer = 0; layer < weights.size(); ++layer) {
        const double shallower = remainingDepthMeters(radius - radii[layer + 1], waveNumberPerMeter);
        weights[layer] = (shallower - deeper) / gravityMetersPerSecondSquared;
        deeper = shallower;
    }
    for (std::size_t cell = 0; cell < columns.size(); ++cell) {
        if (!validSurfaceColumn(grid, cell, heightMeters[cell])) {
            return false;
        }
        double support = 0.;
        for (unsigned layer = 0; layer < weights.size(); ++layer) {
            const auto& response = responses[layer * columns.size() + cell];
            if (!positiveFinite(response.dynamicViscosityPascalSeconds) ||
                !positiveFinite(response.densityKilogramsPerCubicMeter) ||
                !std::isfinite(response.expansivityPerKelvin) ||
                !std::isfinite(response.buoyancyMetersPerSecondSquared)) {
                return false;
            }
            support += weights[layer] * response.buoyancyMetersPerSecondSquared;
        }
        columns[cell] = {.excessHeadMeters = heightMeters[cell] - support};
        if (!std::isfinite(columns[cell].excessHeadMeters)) {
            return false;
        }
    }
    return true;
}

// The same face-normal reconstruction as for closed circulation. Taking
// centre differences directly would drive spurious flow along panel seams.
bool normalDifference(const world::WorldGrid& grid, const MantleEdge& edge, std::span<const SurfaceExchange> columns,
                      double& dropMeters, double& widthToDistance) {
    const auto& corners = grid.cellPolygonCornerDirections[edge.first];
    const auto start = surfaceStartCorner[edge.firstSide];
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
        return false;
    }
    dropMeters = sampleFaceNormal(first, head) - sampleFaceNormal(second, head);
    widthToDistance = width / distance;
    return true;
}

} // namespace

bool requestSurfaceTransfer(const world::WorldGrid& grid, std::span<const MantleEdge> edges,
                            std::span<const MantleResponse> responses, std::span<const double> heightMeters,
                            double densityKilogramsPerCubicMeter, double gravityMetersPerSecondSquared, double seconds,
                            std::span<double> signedMassKilograms, std::span<double> mobility,
                            std::span<SurfaceExchange> columns) {
    const auto count = grid.totalCellCount;
    const auto radius = grid.planetRadiusMeters;
    if (!validSurfaceInputs(grid, edges, heightMeters, densityKilogramsPerCubicMeter, columns, signedMassKilograms) ||
        mobility.size() != edges.size() || sharedSurfaceStorage(signedMassKilograms, mobility) ||
        sharedSurfaceStorage(heightMeters, mobility) || !positiveFinite(gravityMetersPerSecondSquared) ||
        !(seconds >= 0.) || !std::isfinite(seconds)) {
        return false;
    }

    const double waveNumber = grid.panelWidth / radius;
    return pressureHeads(grid, responses, heightMeters, gravityMetersPerSecondSquared, waveNumber, columns) &&
           requestNormalTransfer(grid, edges, responses.last(2 * count), NormalStock::Upper,
                                 densityKilogramsPerCubicMeter, gravityMetersPerSecondSquared, seconds, columns,
                                 signedMassKilograms, mobility);
}

bool requestNormalTransfer(const world::WorldGrid& grid, std::span<const MantleEdge> edges,
                           std::span<const MantleResponse> layers, NormalStock stock,
                           double densityKilogramsPerCubicMeter, double gravityMetersPerSecondSquared, double seconds,
                           std::span<const SurfaceExchange> columns, std::span<double> signedMassKilograms,
                           std::span<double> mobility) {
    const auto count = grid.totalCellCount;
    const auto radius = grid.planetRadiusMeters;
    if (!count || grid.sphericalRadiiMeters.size() != surfaceLoadLayers + 2 || layers.size() != 2 * count ||
        columns.size() != count || signedMassKilograms.size() != edges.size() ||
        (!mobility.empty() && mobility.size() != edges.size()) || !positiveFinite(densityKilogramsPerCubicMeter) ||
        !positiveFinite(gravityMetersPerSecondSquared) || !std::isfinite(seconds) || seconds < 0.) {
        return false;
    }
    // One representative cosine, four equatorial samples per wavelength.
    // Crameri et al. (2012), equations 9–11 and 23. Each adjacent pair contributes
    // its mean viscosity in each layer. Use only the gravity part of Singla, Gorce &
    // Falcon (2026), equation 1, for a minimum response time in melt.
    // The overdamped approximation omits inertial oscillations.
    const double waveNumber = grid.panelWidth / radius;
    const auto& radii = grid.sphericalRadiiMeters;
    const auto mode = layeredMode(waveNumber * (radius - radii[surfaceLoadLayers - 1]));
    const auto surface = layers.last(count);
    const auto substrate = layers.first(count);
    const double spacing = std::numbers::pi / (2. * waveNumber);
    const double gravityTime = 1. / std::sqrt(gravityMetersPerSecondSquared * waveNumber);
    const double resistance = waveNumber / (densityKilogramsPerCubicMeter * gravityMetersPerSecondSquared);
    const double referenceMassPerMeter = densityKilogramsPerCubicMeter * spacing * spacing;
    if (!positiveFinite(gravityTime) || !positiveFinite(resistance) || !positiveFinite(referenceMassPerMeter)) {
        return false;
    }
    for (std::size_t index = 0; index < edges.size(); ++index) {
        if (!validSurfaceEdge(grid, edges, index)) {
            return false;
        }
        const auto& edge = edges[index];
        const double upperSum =
            surface[edge.first].dynamicViscosityPascalSeconds + surface[edge.second].dynamicViscosityPascalSeconds;
        const double basalSum =
            substrate[edge.first].dynamicViscosityPascalSeconds + substrate[edge.second].dynamicViscosityPascalSeconds;
        const double viscositySum = effectiveViscositySum(mode, stock, upperSum, basalSum);
        if (!positiveFinite(viscositySum)) {
            return false;
        }
        const double relaxation = std::max(gravityTime, resistance * viscositySum);
        double dropMeters{}, widthToDistance{};
        if (!positiveFinite(relaxation) || !normalDifference(grid, edge, columns, dropMeters, widthToDistance)) {
            return false;
        }
        // The two aligned neighbours contribute twice the cosine amplitude.
        // On a square a checkerboard contributes eight times. Allow another
        // factor of two for the equiangular metric, then check local bounds.
        // For panel tangents x,y in [-1,1], the inverse metric in the
        // first angular direction is (1+x²+y²)/(1+x²), at most two.
        const double fraction = std::min(-0.5 * std::expm1(-seconds / relaxation), 1. / 16.);
        // Keep the opening request independent of division by time, even at signed zero.
        const double request = fraction * referenceMassPerMeter * (dropMeters * widthToDistance);
        // d(kg/s)/d(g * drop). The exponential has slope 1/(2 tau) at zero,
        // also the representable limit if the fraction underflows.
        const double fractionPerSecond = fraction == 0. ? 0.5 / relaxation : fraction / seconds;
        const double sensitivity =
            fractionPerSecond * referenceMassPerMeter * widthToDistance / gravityMetersPerSecondSquared;
        if (!std::isfinite(request) || !positiveFinite(sensitivity)) {
            return false;
        }
        signedMassKilograms[index] = request;
        if (!mobility.empty()) {
            mobility[index] = sensitivity;
        }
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
