#include "thrust-drive/fn/ThrustDrives.hpp"

#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "plate-contact/fn/PlateContact.hpp"
#include "plate-traction/fn/PlateTraction.hpp"
#include "surface-strain/fn/SurfaceStrain.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::planet {
namespace {

bool positiveFinite(double value) {
    return value > 0. && std::isfinite(value);
}

bool acceptedMotion(const world::WorldGrid& grid, const SurfaceStrainGeometry& geometry,
                    std::span<const world::QuantityCount> counts, double seconds, PlateWorkspace& plate) {
    auto& rates = plate.requestedKilogramsPerSecond;
    rates.resize(counts.size());
    for (std::size_t edge = 0; edge < counts.size(); ++edge) {
        rates[edge] = world::massKilograms({.mass = counts[edge]}) / seconds;
    }
    // Top layer weights already include its reference density and volume.
    plate.motion.resize(grid.totalCellCount);
    return reconstructLayerMotion(geometry, rates, 1., grid.planetRadiusMeters, plate.motion);
}

bool collectDrives(const world::WorldGrid& grid, const MantleNetwork& network, std::span<const MantleResponse> upper,
                   std::span<const world::QuantityCount> counts, double seconds, PlateWorkspace& plate,
                   std::vector<ThrustDrive>& drives) try {
    bool reconstructed = false;
    for (std::size_t index = 0; index < counts.size(); ++index) {
        const auto mass = counts[index];
        if (!mass) {
            continue;
        }
        const auto& edge = network.edges[index];
        if (edge.first >= upper.size() || edge.second >= upper.size() || edge.first == edge.second ||
            edge.firstSide >= 4 || edge.secondSide >= 4 || mass == std::numeric_limits<world::QuantityCount>::min()) {
            return false;
        }
        const auto source = mass > 0 ? edge.first : edge.second;
        const auto host = mass > 0 ? edge.second : edge.first;
        const auto& entering = plate.sections[source];
        const auto& receiving = plate.sections[host];
        const double sourceModulus = entering.strength.shearModulusPascals;
        const double hostModulus = receiving.strength.shearModulusPascals;
        if (!(sourceModulus >= 0. && sourceModulus <= intactShearModulusPascals && hostModulus >= 0. &&
              hostModulus <= intactShearModulusPascals)) {
            return false;
        }
        const double contact = std::min(sourceModulus, hostModulus) / intactShearModulusPascals;
        if (contact == 0.) {
            continue;
        }
        // The Boussinesq contrast selects the sinking side. It never rescales accepted mass.
        const double sourceDensity = upper[source].densityKilogramsPerCubicMeter;
        const double hostDensity = upper[host].densityKilogramsPerCubicMeter;
        if (!positiveFinite(sourceDensity) || !positiveFinite(hostDensity)) {
            return false;
        }
        if (sourceDensity <= hostDensity) {
            continue;
        }

        // Even a disconnected neighbour's flux contributes to the fitted motion.
        // Delay the full reconstruction until a wall can actually carry denser rock.
        if (!reconstructed) {
            if (!acceptedMotion(grid, *network.strain, counts, seconds, plate)) {
                return false;
            }
            reconstructed = true;
        }
        const auto& geometry = network.plateContactGeometry[index];
        const auto motion = plateContactMotion(geometry, plate.motion[edge.first].rotationRadians,
                                               plate.motion[edge.second].rotationRadians, grid.planetRadiusMeters);
        const double shortening = -motion.separationMetersPerSecond * seconds;
        if (shortening <= 0.) {
            continue;
        }
        const auto compression = [&](std::uint32_t cell) {
            return plateCompressionPascals(plate.resistance[cell], plate.motion[cell],
                                           plate.sections[cell].volumeCubicMeters, geometry.up, geometry.normal);
        };
        const auto sourceCompression = compression(source);
        const auto hostCompression = compression(host);
        if (!sourceCompression || !hostCompression) {
            return false;
        }
        // The common normal load cannot exceed what either side transmits.
        const double pressure = std::min(*sourceCompression, *hostCompression);
        if (pressure <= 0.) {
            continue;
        }
        const double sliding = motion.slidingMetersPerSecond * seconds;
        if (!std::isfinite(shortening) || !std::isfinite(sliding) || !positiveFinite(entering.thicknessMeters) ||
            !positiveFinite(receiving.thicknessMeters) || !positiveFinite(entering.viscosityPascalSeconds)) {
            return false;
        }
        drives.push_back({.edgeIndex = index,
                          .hostCellIndex = host,
                          .hostSide = mass > 0 ? edge.secondSide : edge.firstSide,
                          .sourceCellIndex = source,
                          .acceptedMassCounts = mass > 0 ? mass : -mass,
                          .edgeLengthMeters = geometry.lengthMeters,
                          .shorteningMeters = shortening,
                          .slidingMeters = sliding,
                          .compressionPascals = pressure,
                          .densityContrastKilogramsPerCubicMeter = sourceDensity - hostDensity,
                          .connectedFraction = contact,
                          .viscosityPascalSeconds = entering.viscosityPascalSeconds,
                          .thicknessMeters = std::min(entering.thicknessMeters, receiving.thicknessMeters)});
    }
    return true;
} catch (const std::invalid_argument&) {
    return false;
} catch (const std::overflow_error&) {
    return false;
}

} // namespace

bool thrustDrives(const world::WorldGrid& grid, const MantleNetwork& network, std::span<const MantleResponse> responses,
                  double seconds, MantleWorkspace& workspace, std::vector<ThrustDrive>& drives) {
    drives.clear();
    const auto width = grid.totalCellCount;
    const auto edges = network.edges.size();
    auto& plate = workspace.plate;
    if (!width || !positiveFinite(seconds) || !positiveFinite(grid.planetRadiusMeters) || !network.strain ||
        edges != 2 * width || network.plateContactGeometry.size() != edges ||
        responses.size() != mantleLayers * width || plate.sections.size() != width ||
        plate.resistance.size() != width ||
        workspace.faceMassCounts.size() != mantleLayers * edges + (mantleLayers - 1) * width) {
        return false;
    }
    const auto counts = std::span{workspace.faceMassCounts}.subspan((mantleLayers - 1) * edges, edges);
    if (!collectDrives(grid, network, responses.last(width), counts, seconds, plate, drives)) {
        drives.clear();
        return false;
    }
    return true;
}

} // namespace derivean::simulation::planet
