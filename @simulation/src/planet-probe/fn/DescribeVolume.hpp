#pragma once

#include "fault-probe/fn/DescribeFaults.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "planet-probe/fn/DescribeLava.hpp"
#include "planet-probe/fn/DescribeMagma.hpp"
#include "planet-probe/fn/DescribeMantleFlow.hpp"
#include "planet-probe/fn/DescribeMaterial.hpp"
#include "planet-probe/fn/DescribeRelief.hpp"
#include "planet-probe/fn/DescribeVoxel.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "plate-probe/fn/DescribePlates.hpp"
#include "relief-profile/fn/ReliefProfile.hpp"
#include "shell-support/fn/ShellThickness.hpp"
#include "silicate-sample/fn/SampleSilicate.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"
#include "terrain-probe/fn/DescribeTerrain.hpp"
#include "thrust-probe/fn/DescribeUnderthrusts.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/Partition.hpp"
#include "world-volume/fn/Volume.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <nlohmann/json.hpp>

#include <cmath>
#include <optional>

namespace derivean::simulation::planet {

// Extra cuts are private to the query and start at the confirmed leaves.
[[nodiscard]] inline nlohmann::json describeVolume(const PlanetMaterials& materials,
                                                   const world::Vector3Double& direction, double depthMeters,
                                                   unsigned horizontalRefinements = 0, unsigned depthRefinements = 0,
                                                   const world::VoxelProbe& probe = {}) {
    if (!materials.inventory || !materials.inventory->grid || horizontalRefinements > world::maximumRefinements ||
        depthRefinements > world::maximumRefinements) {
        return nullptr;
    }
    const auto& grid = *materials.inventory->grid;
    auto partition = materials.inventory->partition;
    auto sample = world::sampleVolume(grid, partition, direction, depthMeters);
    if (!sample) {
        return nullptr;
    }
    for (unsigned level = 0; level < horizontalRefinements + depthRefinements; ++level) {
        const auto division = level < horizontalRefinements ? world::Division::Horizontal : world::Division::Depth;
        if (!world::splitVolume(grid, partition, sample->address, division)) {
            return nullptr;
        }
        sample = world::sampleVolume(grid, partition, direction, depthMeters);
        if (!sample) {
            return nullptr;
        }
    }

    const auto cube = world::probeCube(grid, direction, depthMeters, probe);
    const auto& inventory = *materials.inventory;
    const auto column = world::locateSurfaceCell(grid, direction);
    if (column >= grid.totalCellCount ||
        (!inventory.surfaceDisplacementsMeters.empty() &&
         inventory.surfaceDisplacementsMeters.size() != grid.totalCellCount) ||
        (!inventory.basalDisplacementsMeters.empty() &&
         inventory.basalDisplacementsMeters.size() != grid.totalCellCount)) {
        return nullptr;
    }
    const double surfaceHeightMeters = world::surfaceDisplacementMeters(inventory, column);
    if (!std::isfinite(surfaceHeightMeters) ||
        (!inventory.basalDisplacementsMeters.empty() && !std::isfinite(inventory.basalDisplacementsMeters[column]))) {
        return nullptr;
    }
    const auto root = world::baseVolume(sample->address);
    // Use the requested radius for both probes. The norm of the projected centre can cross a radial cut.
    const double radiusMeters = grid.planetRadiusMeters - depthMeters;
    auto owner = world::displacedOwner(inventory, root, radiusMeters);
    std::optional<world::TerrainColumn> terrain;
    if (inventory.terrain) {
        // Probe rotations change the voxel axes, never the radial sampling direction.
        terrain = world::terrainColumn(*inventory.terrain, world::normalizeVector(direction));
        owner = world::terrainOwner(grid, owner, *terrain, -depthMeters);
    }
    const auto view = world::materialAt(inventory, owner);
    const auto center = world::materialWithinView(view, cube.centerMeters);
    const auto specificEnergy = world::specificInternalEnergyInRegion(inventory, center);
    auto profile = describeMaterial(view, sample->address, center, specificEnergy);
    auto voxel = describeVoxel(inventory, partition, cube, center, specificEnergy);
    if (voxel.is_null()) {
        return nullptr;
    }
    auto faces = nlohmann::json::array();
    for (const auto& part : world::faceParts(grid, partition, sample->address)) {
        const auto& vector = part.outwardAreaVectorSquareMeters;
        nlohmann::json neighbor = nullptr;
        if (part.neighbor) {
            neighbor = {{"address", describeAddress(*part.neighbor)},
                        {"side", part.neighborSide},
                        {"volumeCubicMeters", world::volumeCubicMeters(grid, *part.neighbor)}};
        }
        faces.push_back(
            {{"side", part.side},
             {"areaSquareMeters", part.areaSquareMeters},
             {"outwardAreaVectorSquareMeters", {vector.coordinateX, vector.coordinateY, vector.coordinateZ}},
             {"neighbor", std::move(neighbor)}});
    }
    nlohmann::json volume{{"address", describeAddress(sample->address)},
                          {"volumeCubicMeters", sample->volumeCubicMeters},
                          {"depthMeters", depthMeters},
                          {"surfaceHeightMeters", surfaceHeightMeters},
                          {"innerRadiusOnRayMeters", sample->innerRadiusOnRayMeters},
                          {"outerRadiusOnRayMeters", sample->outerRadiusOnRayMeters},
                          {"planetRadiusMeters", grid.planetRadiusMeters},
                          {"outerBoundaryRadiusMeters", grid.outerRadiusMeters},
                          {"panelWidth", grid.panelWidth},
                          {"voxel", std::move(voxel)},
                          {"faceParts", std::move(faces)},
                          {"materialProfile", std::move(profile)}};
    if (terrain) {
        volume["terrain"] = describeTerrain(*terrain, -depthMeters, owner, center.state);
    }
    if (const auto relief = reliefProfile(materials, column)) {
        volume["relief"] = describeRelief(*relief);
    }
    if (!inventory.underthrusts.empty()) {
        if (!appendUnderthrusts(volume, materials, column, cube.centerMeters)) {
            return nullptr;
        }
        // The column keeps its profiles, but the centre can lie in a gap in the host.
        if (terrain && (center.owners.empty() || !world::terrainContains(*terrain, -depthMeters))) {
            volume.erase("underthrustAtPoint");
        }
    }
    if (materials.faultSurvey) {
        volume["faults"] = describeFaults(*materials.faultSurvey, grid.totalCellCount, column, cube.centerMeters,
                                          depthMeters, surfaceHeightMeters);
        if (terrain && !volume.at("faults").is_null()) {
            volume.at("terrain")["faultsInsideOpeningScope"] = "marker-walls-only";
        }
    }
    if (materials.hydrostaticProfile) {
        const auto hydrostatics = sampleHydrostaticProfile(*materials.hydrostaticProfile, radiusMeters);
        if (!hydrostatics) {
            return nullptr;
        }
        if (const auto silicate = sampleSilicate(inventory, center, hydrostatics->pressurePascals)) {
            volume.at("materialProfile")["silicate"] = {{"temperatureKelvin", silicate->temperatureKelvin},
                                                        {"meltMassFraction", silicate->meltMassFraction},
                                                        {"solidusKelvin", silicate->solidusKelvin},
                                                        {"liquidusKelvin", silicate->liquidusKelvin}};
            // A mean phase fraction of distinct owners is not a mechanical contact law.
            if (center.owners.size() == 1) {
                const auto strength = silicateStrength(*silicate, hydrostatics->pressurePascals);
                if (!strength) {
                    return nullptr;
                }
                volume["supportDurationSeconds"] = supportDurationSeconds;
                volume["silicateStrength"] = {
                    {"dynamicViscosityPascalSeconds", strength->dynamicViscosityPascalSeconds},
                    {"shearModulusPascals", strength->shearModulusPascals},
                    {"tensileStrengthPascals", strength->tensileStrengthPascals},
                    {"shearStrengthPascals", strength->shearStrengthPascals},
                    {"retainedShearModulusPascals", strength->retainedShearModulusPascals},
                    {"retainedShearStrengthPascals", strength->retainedShearStrengthPascals},
                };
            }
        }
        // Column support is independent of the selected point. Unsupported stock layouts omit
        // this reading even with a mantle network. Checkpoint read failures still propagate.
        if (const auto thickness = shellThicknessMeters(inventory, *materials.hydrostaticProfile, column)) {
            volume["supportDurationSeconds"] = supportDurationSeconds;
            volume["shellThicknessMeters"] = *thickness;
        }
        volume["hydrostatics"] = {
            {"enclosedMassKilograms", hydrostatics->enclosedMassKilograms},
            {"gravityMetersPerSecondSquared", hydrostatics->gravityMetersPerSecondSquared},
            {"pressurePascals", hydrostatics->pressurePascals},
            {"referenceDensityKilogramsPerCubicMeter", hydrostatics->referenceDensityKilogramsPerCubicMeter},
        };
    }
    // A displaced surface can put a point above the reference sphere inside the top stock or vice versa.
    std::optional<std::size_t> silicateLayer;
    if (owner.block != world::centerBlock && owner.root[2] >= grid.transitionIntervals &&
        owner.root[2] - grid.transitionIntervals < grid.sphericalRadiiMeters.size() - 2) {
        silicateLayer = owner.root[2] - grid.transitionIntervals;
    }
    if (materials.mantleFlow && materials.mantleFlow->plateSurvey) {
        volume["plates"] = describePlates(*materials.mantleFlow, grid, column, silicateLayer);
    }
    // A privately refined cell has no independently solved face rates.
    if (materials.mantleFlow && materials.network && sample->address == root && silicateLayer) {
        volume["mantleFlow"] = describeMantleFlow(*materials.mantleFlow, *materials.network, grid, owner);
    }
    if (!appendMagma(volume, materials, column) || !appendLava(volume, materials, column)) {
        return nullptr;
    }
    return volume;
}

} // namespace derivean::simulation::planet
