#include "surface-strain/fn/SurfaceStrain.hpp"

#include "mantle-exchange/fn/MixColumn.hpp"
#include "surface-strain/schema/SurfaceStrainGeometry.hpp"
#include "world-balance/fn/Quantities.hpp"

namespace derivean::simulation::planet {

namespace {

bool reconstructMotion(const SurfaceStrainGeometry& geometry, std::span<const double> kilograms,
                       double inverseRelativeVolume, double radiusMeters, std::span<SurfaceStrain> output,
                       std::span<const double> openingHeightsMeters = {},
                       std::span<const double> closingHeightsMeters = {}) {
    const auto uplift = [&](std::size_t cell) {
        return closingHeightsMeters[cell] - openingHeightsMeters[cell];
    };
    for (std::size_t cell = 0; cell < output.size(); ++cell) {
        const auto& stencil = geometry.stencils[cell];
        std::array<double, 6> response{};
        for (unsigned wall = 0; wall < stencil.edges.size(); ++wall) {
            const double mass = kilograms[stencil.edges[wall]];
            const auto& weights = stencil.weightsPerKilogram[wall];
            for (unsigned component = 0; component < response.size(); ++component) {
                response[component] += weights[component] * mass;
            }
        }
        // With uniform angular motion through the layer, the side integral and the volume
        // per steradian both scale with the integral of r² dr. Scale the fitted coefficients once.
        for (double& component : response) {
            component *= inverseRelativeVolume;
        }
        const auto [eastRotation, northRotation, radialRotation, eastStrain, northStrain, shear] = response;
        const auto& up = stencil.up;
        const auto& east = stencil.east;
        const auto& north = stencil.north;
        const auto rotation = world::addVectors(
            world::addVectors(world::scaleVector(east, eastRotation), world::scaleVector(north, northRotation)),
            world::scaleVector(up, radialRotation));
        const auto tangent = world::scaleVector(world::computeCrossProduct(rotation, up), radiusMeters);
        double change = 0.;
        world::Vector3Double slope{};
        if (!openingHeightsMeters.empty()) {
            change = uplift(cell);
            for (unsigned side = 0; side < stencil.neighbors.size(); ++side) {
                slope = world::addVectors(slope, world::scaleVector(stencil.gradientPerMeter[side],
                                                                    uplift(stencil.neighbors[side]) - change));
            }
        }
        // Beuthe (2008), equations 12–13 and section 7.6. A uniform rise
        // changes both arc lengths. A rigid rotation strains neither one.
        const double dilation = change / radiusMeters;
        if (!std::isfinite(world::computeVectorLengthSquared(tangent)) ||
            !std::isfinite(world::computeVectorLengthSquared(slope)) || !std::isfinite(radialRotation) ||
            !std::isfinite(eastStrain + dilation) || !std::isfinite(northStrain + dilation) || !std::isfinite(shear)) {
            return false;
        }
        output[cell] = {up,
                        east,
                        north,
                        tangent,
                        change,
                        rotation,
                        radialRotation,
                        eastStrain + dilation,
                        northStrain + dilation,
                        shear,
                        slope};
    }
    return true;
}

} // namespace

bool reconstructLayerMotion(const SurfaceStrainGeometry& geometry, std::span<const double> lateralKilograms,
                            double relativeVolume, double radiusMeters, std::span<SurfaceStrain> output) {
    const auto columns = geometry.stencils.size();
    if (!columns || lateralKilograms.size() != 2 * columns || output.size() != columns || !(relativeVolume > 0.) ||
        !std::isfinite(relativeVolume) || !(radiusMeters > 0.) || !std::isfinite(radiusMeters)) {
        return false;
    }
    return reconstructMotion(geometry, lateralKilograms, 1. / relativeVolume, radiusMeters, output);
}

bool reconstructSurfaceStrain(const SurfaceStrainGeometry& geometry,
                              std::span<const world::QuantityCount> faceMassCounts,
                              std::span<const double> openingHeightsMeters,
                              std::span<const double> closingHeightsMeters, std::span<SurfaceStrain> output) {
    const auto columns = geometry.stencils.size();
    if (!columns || faceMassCounts.size() != (3 * mantleLayers - 1) * columns ||
        openingHeightsMeters.size() != columns || closingHeightsMeters.size() != columns || output.size() != columns) {
        return false;
    }
    const auto edges = 2 * columns;
    const auto walls = faceMassCounts.subspan((mantleLayers - 1) * edges, edges);
    // Each signed count is shared by the two incident cells and several transverse stencils.
    std::vector<double> kilograms;
    kilograms.reserve(edges);
    for (const auto count : walls) {
        kilograms.push_back(world::massKilograms({.mass = count}));
    }
    return reconstructMotion(geometry, kilograms, 1., geometry.radiusMeters, output, openingHeightsMeters,
                             closingHeightsMeters);
}

} // namespace derivean::simulation::planet
