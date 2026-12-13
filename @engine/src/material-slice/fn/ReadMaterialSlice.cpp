#include "material-slice/fn/ReadMaterialSlice.hpp"

#include "planet-material/fn/SpecificEnergyDeviation.hpp"
#include "silicate-sample/fn/SampleSilicate.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-volume/fn/Partition.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine {
namespace {

using namespace world;

MaterialReading describeRegion(const MaterialView& view, Vector3Double position,
                               std::optional<double> pressurePascals) {
    const auto& inventory = *view.inventory;
    const auto region = materialWithinView(view, position);
    MaterialReading reading{region.state};
    if (region.state == MaterialState::Empty) {
        reading.densityKilogramsPerCubicMeter = 0.;
    } else if (!region.owners.empty()) {
        if (region.state == MaterialState::Single) {
            reading.identity = identityAt(inventory, region.owners.front());
        }
        double density = 0.;
        for (const auto& owner : region.owners) {
            const double support = portionSupportCubicMeters(inventory, owner);
            if (!(support > 0.)) {
                return {};
            }
            density += massKilograms(portionAt(inventory, owner).balance) / support;
        }
        if (!std::isfinite(density)) {
            return {};
        }
        reading.densityKilogramsPerCubicMeter = density;
        reading.specificInternalEnergyJoulesPerKilogram = specificInternalEnergyInRegion(inventory, region);
        if (pressurePascals) {
            reading.silicate = simulation::planet::sampleSilicate(inventory, region, *pressurePascals);
        }
    }
    return reading;
}

MaterialReading describeVolume(const MaterialView& view, double ownerVolumeCubicMeters, std::size_t cell,
                               double depthMeters, std::optional<double> pressurePascals) {
    const auto& inventory = *view.inventory;
    if (inventory.layouts.contains(view.owner) || inventory.partIndex.contains(view.owner) ||
        std::ranges::any_of(view.portions, isAdvected)) {
        const auto& grid = *inventory.grid;
        return describeRegion(view, probeCube(grid, grid.cellDirections[cell], depthMeters).centerMeters,
                              pressurePascals);
    }

    MaterialReading reading{view.state};
    if (view.state == MaterialState::Empty) {
        reading.densityKilogramsPerCubicMeter = 0.;
    } else if (view.state == MaterialState::Single || view.state == MaterialState::Mixture) {
        if (view.state == MaterialState::Single) {
            reading.identity = definitionAt(view, 0).identity;
        }
        double mass = 0.;
        for (const auto& portion : view.portions) {
            mass += massKilograms(portion.balance);
        }
        const double volume = ownerVolumeCubicMeters + surfaceVolumeChangeCubicMeters(inventory, view.owner);
        if (!(volume > 0.) || !std::isfinite(mass / volume)) {
            return {};
        }
        reading.densityKilogramsPerCubicMeter = mass / volume;
        reading.specificInternalEnergyJoulesPerKilogram = specificInternalEnergyJoulesPerKilogram(view);
        if (pressurePascals) {
            reading.silicate = simulation::planet::sampleSilicate(view, *pressurePascals);
        }
    }
    return reading;
}

} // namespace

std::vector<VolumeReading> readMaterialSlice(const world::MaterialInventory& inventory, double depthMeters,
                                             std::optional<double> pressurePascals) {
    if (!inventory.grid) {
        return {};
    }
    const auto& grid = *inventory.grid;
    if (grid.cellDirections.size() != grid.totalCellCount) {
        return {};
    }
    const double radiusMeters = grid.planetRadiusMeters - depthMeters;
    std::vector<VolumeReading> readings(grid.totalCellCount);

    struct Request {
        world::VolumeAddress owner;
        double ownerVolumeCubicMeters;
        std::size_t cell;
    };

    std::vector<Request> requests;
    if (inventory.backing) {
        requests.reserve(readings.size());
    }
    world::MaterialView cursor{};
    const auto read = [&](const Request& request) {
        world::readMaterialRange(inventory, request.owner, cursor);
        auto& material = readings[request.cell].material;
        material = describeVolume(cursor, request.ownerVolumeCubicMeters, request.cell, depthMeters, pressurePascals);
        if (material.identity && material.specificInternalEnergyJoulesPerKilogram) {
            material.specificEnergyDeviationJoulesPerKilogram = simulation::planet::specificEnergyDeviation(
                *material.identity, *material.specificInternalEnergyJoulesPerKilogram);
        }
    };
    for (std::size_t cell = 0; cell < readings.size(); ++cell) {
        const auto sample = world::sampleVolume(grid, inventory.partition, grid.cellDirections[cell], depthMeters);
        if (!sample) {
            return {};
        }
        auto owner = world::displacedOwner(inventory, world::baseVolume(sample->address), radiusMeters);
        if (inventory.terrain) {
            const auto column = world::terrainColumn(*inventory.terrain, grid.cellDirections[cell]);
            owner = world::terrainOwner(grid, owner, column, -depthMeters);
        }
        readings[cell].ownerRadialIndex = owner.root[2];
        readings[cell].volumeCubicMeters = sample->volumeCubicMeters;
        const double ownerVolume =
            owner == sample->address ? sample->volumeCubicMeters : world::volumeCubicMeters(grid, owner);
        const Request request{owner, ownerVolume, cell};
        if (inventory.backing) {
            requests.push_back(request);
        } else {
            read(request);
        }
    }
    // A spherical cut through the transition or cube revisits planes in surface order.
    // Group disk reads by plane so even a one-plane cache reads each owner plane just once.
    std::ranges::sort(requests, {}, [](const Request& request) {
        return std::pair{request.owner.block, request.owner.root[2]};
    });
    for (const auto& request : requests) {
        read(request);
    }
    return readings;
}

} // namespace derivean::engine
