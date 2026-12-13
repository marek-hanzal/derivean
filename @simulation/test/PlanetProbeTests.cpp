#include "SimulationTestSupport.hpp"
#include "planet-probe/fn/DescribeVolume.hpp"
#include "planet/fn/PlanetState.hpp"

namespace derivean::simulation::test {

int runPlanetProbeTests() {
    int failures = 0;
    const auto initial = planet::initializePlanet().value();
    const auto& source = *initial.materials;
    const auto& grid = *initial.grid;
    const auto direction = grid.cellDirections.at(2681);
    constexpr double depthMeters = 750.;
    const auto sample = world::sampleVolume(grid, source.inventory->partition, direction, depthMeters).value();
    const world::VoxelProbe probe{.yawDegrees = 15., .pitchDegrees = -25., .rollDegrees = 45.};
    const auto volume = planet::describeVolume(source, direction, depthMeters, 3, 2, probe);
    const auto& voxel = volume.at("voxel");
    const auto& share = voxel.at("shares").at(0);
    requireSimulationCondition(failures,
                               volume.at("address").at("horizontalLevel") == 3 &&
                                   volume.at("address").at("depthLevel") == 2 &&
                                   volume.at("volumeCubicMeters") < sample.volumeCubicMeters &&
                                   !volume.at("faceParts").empty() && source.inventory->partition.empty(),
                               "A rotated voxel and query refinements leave the production partition intact");
    requireSimulationCondition(failures,
                               volume.at("materialProfile") == nlohmann::json{{"state", "unavailable"}} &&
                                   voxel.at("centerMaterial").at("state") == "unavailable" &&
                                   voxel.at("ownerStocks").empty() && share.at("state") == "unavailable" &&
                                   !share.contains("projectedMassKilograms") &&
                                   !share.contains("projectedInternalEnergyJoules"),
                               "An unassigned root has geometry and no inferred stock or energy");
    auto assigned = std::make_shared<world::MaterialInventory>(*source.inventory);
    requireSimulationCondition(failures, world::assignMaterial(*assigned, sample.address, {}),
                               "The control explicitly assigns empty space");
    const auto empty = planet::describeVolume({assigned}, direction, depthMeters, 3, 2, probe);
    const auto& emptyVoxel = empty.at("voxel");
    const auto& emptyShare = emptyVoxel.at("shares").at(0);
    requireSimulationCondition(
        failures,
        empty.at("materialProfile").at("state") == "empty" && emptyVoxel.at("centerMaterial").at("state") == "empty" &&
            emptyShare.at("state") == "empty" && emptyShare.at("projectedMassKilograms") == 0. &&
            emptyShare.at("projectedInternalEnergyJoules") == 0. && emptyVoxel.at("parts") == voxel.at("parts") &&
            world::materialAt(*source.inventory, sample.address).state == world::MaterialState::Unavailable,
        "Only an explicit empty assignment confirms zero mass in the same geometry");
    requireSimulationCondition(
        failures,
        planet::describeVolume(source, direction, grid.planetRadiusMeters + 1.).is_null() &&
            planet::describeVolume(source, direction, depthMeters, world::maximumRefinements + 1).is_null(),
        "Invalid spatial queries do not manufacture a profile");
    return failures;
}

} // namespace derivean::simulation::test
