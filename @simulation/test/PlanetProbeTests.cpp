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
    const auto& profile = volume.at("materialProfile");
    const auto& portion = profile.at("portions").at(0);
    requireSimulationCondition(
        failures,
        profile.at("state") == "single" && profile.at("scope") == "containing-volume" &&
            profile.at("ownerVolumeCubicMeters") == sample.volumeCubicMeters && portion.at("material") == "silicate" &&
            voxel.at("ownerStocks").size() == 1 &&
            voxel.at("ownerStocks").at(0).at("exactBalance") == portion.at("exactBalance") &&
            voxel.at("centerMaterial").at("owners").at(0).at("identifier") == portion.at("identifier"),
        "Refined volume and rotated voxel refer to one original silicate stock at cell 2681, depth 750 m");
    requireSimulationNear(failures, "Silicate profile at cell 2681, depth 750 m",
                          profile.at("specificInternalEnergyJoulesPerKilogram"), 4.e6, 2.e-9, "J/kg");
    requireSimulationCondition(failures,
                               volume.at("address").at("horizontalLevel") == 3 &&
                                   volume.at("address").at("depthLevel") == 2 &&
                                   volume.at("volumeCubicMeters") < sample.volumeCubicMeters &&
                                   !volume.at("faceParts").empty() && source.inventory->partition.empty(),
                               "A rotated voxel and query refinements leave the production partition intact");
    // Just beyond the cut tolerance, reconstructing depth from the projected
    // Cartesian centre can select the opposite side of the radial interface.
    const auto checkCut = [&](std::size_t cell, double depth, const char* material, const char* description) {
        const auto cut = planet::describeVolume(source, grid.cellDirections.at(cell), depth);
        const auto& stock = cut.at("materialProfile");
        const auto& cube = cut.at("voxel");
        const auto& owners = cube.at("centerMaterial").at("owners");
        const auto& owner = stock.at("portions").at(0);
        requireSimulationCondition(failures,
                                   owner.at("material") == material && owners.size() == 1 &&
                                       owners.at(0).at("identifier") == owner.at("identifier") &&
                                       stock.contains("specificInternalEnergyJoulesPerKilogram") &&
                                       stock.at("specificInternalEnergyJoulesPerKilogram") ==
                                           stock.at("ownerSpecificInternalEnergyJoulesPerKilogram") &&
                                       cube.at("centerSpecificInternalEnergyJoulesPerKilogram") ==
                                           stock.at("specificInternalEnergyJoulesPerKilogram"),
                                   description);
    };
    checkCut(2681, 2891000.0000000284, "metal",
             "Cell 2681, depth 2891000.0000000284 m must read metal everywhere at the point");
    checkCut(0, 0.000000032, "silicate", "Cell 0, depth 0.000000032 m must read silicate everywhere at the point");
    auto control = std::make_shared<world::MaterialInventory>(world::makeInventory(initial.grid, {}, {}, {}).value());
    const auto unassigned = planet::describeVolume({control}, direction, depthMeters, 3, 2, probe);
    const auto& unknownVoxel = unassigned.at("voxel");
    const auto& share = unknownVoxel.at("shares").at(0);
    requireSimulationCondition(
        failures,
        unassigned.at("materialProfile").at("state") == "unavailable" &&
            !unassigned.at("materialProfile").contains("specificInternalEnergyJoulesPerKilogram") &&
            unknownVoxel.at("centerMaterial").at("state") == "unavailable" && unknownVoxel.at("ownerStocks").empty() &&
            share.at("state") == "unavailable" && !share.contains("projectedMassKilograms") &&
            !share.contains("projectedInternalEnergyJoules"),
        "An unassigned root has geometry and no inferred stock or energy");
    requireSimulationCondition(failures, world::assignMaterial(*control, sample.address, {}),
                               "The control explicitly assigns empty space");
    const auto empty = planet::describeVolume({control}, direction, depthMeters, 3, 2, probe);
    const auto& emptyVoxel = empty.at("voxel");
    const auto& emptyShare = emptyVoxel.at("shares").at(0);
    requireSimulationCondition(
        failures,
        empty.at("materialProfile").at("state") == "empty" && emptyVoxel.at("centerMaterial").at("state") == "empty" &&
            emptyShare.at("state") == "empty" && emptyShare.at("projectedMassKilograms") == 0. &&
            emptyShare.at("projectedInternalEnergyJoules") == 0. && emptyVoxel.at("parts") == voxel.at("parts") &&
            !empty.at("materialProfile").contains("specificInternalEnergyJoulesPerKilogram") &&
            world::materialAt(*source.inventory, sample.address).state == world::MaterialState::Single,
        "Only an explicit empty assignment confirms zero mass in the same geometry");
    requireSimulationCondition(
        failures,
        planet::describeVolume(source, direction, grid.planetRadiusMeters + 1.).is_null() &&
            planet::describeVolume(source, direction, depthMeters, world::maximumRefinements + 1).is_null(),
        "Invalid spatial queries do not manufacture a profile");
    return failures;
}

} // namespace derivean::simulation::test
