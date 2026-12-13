#pragma once

#include "hydrostatics/fn/Hydrostatics.hpp"
#include "planet-probe/fn/DescribeMantleFlow.hpp"
#include "planet-probe/fn/DescribeMaterial.hpp"
#include "planet-probe/fn/DescribeVoxel.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "shell-support/fn/ShellThickness.hpp"
#include "silicate-sample/fn/SampleSilicate.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-volume/fn/Partition.hpp"
#include "world-volume/fn/Volume.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <nlohmann/json.hpp>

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
    const auto root = world::baseVolume(sample->address);
    // Use the requested radius for both probes. The norm of the projected centre can cross a radial cut.
    const double radiusMeters = grid.planetRadiusMeters - depthMeters;
    const auto owner = world::displacedOwner(inventory, root, radiusMeters);
    const auto view = world::materialAt(inventory, owner);
    const auto column = world::locateSurfaceCell(grid, direction);
    if (column >= grid.totalCellCount) {
        return nullptr;
    }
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
                          {"surfaceHeightMeters", world::surfaceDisplacementMeters(inventory, column)},
                          {"innerRadiusOnRayMeters", sample->innerRadiusOnRayMeters},
                          {"outerRadiusOnRayMeters", sample->outerRadiusOnRayMeters},
                          {"planetRadiusMeters", grid.planetRadiusMeters},
                          {"outerBoundaryRadiusMeters", grid.outerRadiusMeters},
                          {"panelWidth", grid.panelWidth},
                          {"voxel", std::move(voxel)},
                          {"faceParts", std::move(faces)},
                          {"materialProfile", std::move(profile)}};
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
        // The entire column supports the surface, even if the selected point is in space or metal.
        if (const auto thickness = shellThicknessMeters(inventory, *materials.hydrostaticProfile, column)) {
            volume["supportDurationSeconds"] = supportDurationSeconds;
            volume["shellThicknessMeters"] = *thickness;
        } else if (materials.network) {
            return nullptr;
        }
        volume["hydrostatics"] = {
            {"enclosedMassKilograms", hydrostatics->enclosedMassKilograms},
            {"gravityMetersPerSecondSquared", hydrostatics->gravityMetersPerSecondSquared},
            {"pressurePascals", hydrostatics->pressurePascals},
            {"referenceDensityKilogramsPerCubicMeter", hydrostatics->referenceDensityKilogramsPerCubicMeter},
        };
    }
    // A privately refined cell has no independently solved face rates.
    if (materials.mantleFlow && materials.network && sample->address == root && owner.block != world::centerBlock &&
        owner.root[2] >= grid.transitionIntervals &&
        owner.root[2] - grid.transitionIntervals < grid.sphericalRadiiMeters.size() - 2) {
        volume["mantleFlow"] = describeMantleFlow(*materials.mantleFlow, *materials.network, grid, owner);
    }
    return volume;
}

} // namespace derivean::simulation::planet
