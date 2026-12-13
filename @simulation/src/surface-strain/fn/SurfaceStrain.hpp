#pragma once

#include "surface-strain/schema/SurfaceStrain.hpp"
#include "world-balance/schema/MaterialBalance.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <memory>
#include <span>

namespace derivean::world {
struct WorldGrid;
}

namespace derivean::simulation::planet {

struct MantleNetwork;
struct SurfaceStrainGeometry;

// Immutable weights for the reference shell. A single cell per panel cannot resolve all shear components.
[[nodiscard]] std::shared_ptr<const SurfaceStrainGeometry> prepareSurfaceStrain(const world::WorldGrid& grid,
                                                                                const MantleNetwork& network);

// Use only geometry from prepareSurfaceStrain for this grid and network.
// Full signed face counts in network order, including both circulation and free-surface motion.
// Provide opening and closing heights of this same physical interval. Only consume output on success.
[[nodiscard]] bool reconstructSurfaceStrain(const SurfaceStrainGeometry& geometry,
                                            std::span<const world::QuantityCount> faceMassCounts,
                                            std::span<const double> openingHeightsMeters,
                                            std::span<const double> closingHeightsMeters,
                                            std::span<SurfaceStrain> output);

// One signed lateral value per MantleEdge (first to second), no uplift. Use the same prepared
// geometry and density. relativeVolume is the layer's volume per steradian divided by the top
// layer's. Evaluate the tangent displacement at radiusMeters. With kg/s instead of kg, read
// displacement, rotation and strain as rates (m/s, rad/s and 1/s). Only consume output on success.
[[nodiscard]] bool reconstructLayerMotion(const SurfaceStrainGeometry& geometry,
                                          std::span<const double> lateralKilograms, double relativeVolume,
                                          double radiusMeters, std::span<SurfaceStrain> output);

// Second side minus first for a unit tangent normal directed from first to second.
// Subtract the common rotation (transport on the sphere and local spin) but retain differential uplift.
[[nodiscard]] inline world::Vector3Double surfaceRelativeDisplacementMeters(const SurfaceStrain& strain,
                                                                            world::Vector3Double unitNormal,
                                                                            double separationMeters) noexcept {
    const double east = world::computeDotProduct(unitNormal, strain.east);
    const double north = world::computeDotProduct(unitNormal, strain.north);
    const auto tangent =
        world::addVectors(world::scaleVector(strain.east, strain.eastStrain * east + strain.eastNorthStrain * north),
                          world::scaleVector(strain.north, strain.eastNorthStrain * east + strain.northStrain * north));
    const auto vertical =
        world::scaleVector(strain.up, world::computeDotProduct(strain.heightChangeGradient, unitNormal));
    return world::scaleVector(world::addVectors(tangent, vertical), separationMeters);
}

} // namespace derivean::simulation::planet
