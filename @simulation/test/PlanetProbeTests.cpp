#include "SimulationTestSupport.hpp"
#include "planet-probe/fn/DescribeVolume.hpp"
#include "planet/fn/PlanetState.hpp"
#include "world-balance/fn/Encoding.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-layout/fn/Layout.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <string_view>

namespace derivean::simulation::test {

namespace {

constexpr auto deviationField = "specificEnergyDeviationJoulesPerKilogram";

// Project the two halves of each positive v2 count independently of the production converter.
double projectCount(world::QuantityCount count, int fractionBits) {
    const auto bits = static_cast<world::UnsignedCount>(count);
    const auto upper = static_cast<std::uint64_t>(bits >> 64u);
    const auto lower = static_cast<std::uint64_t>(bits);
    return std::ldexp(static_cast<double>(upper), 64 - fractionBits) +
           std::ldexp(static_cast<double>(lower), -fractionBits);
}

void checkStoredProfile(int& failures, const world::MaterialInventory& inventory, const world::VolumeSample& sample,
                        const nlohmann::json& profile, const char* material, const char* description) {
    const auto view = world::materialAt(inventory, sample.address);
    if (view.portions.size() != 1) {
        requireSimulationCondition(failures, false, description);
        return;
    }
    const auto& balance = view.portions.front().balance;
    const auto& portion = profile.at("portions").at(0);
    const auto mass = projectCount(balance.mass, 50);
    const auto specificEnergy = projectCount(balance.internalEnergy, 32) / mass;
    const double reference = std::string_view(material) == "metal" ? 4.5e6 : 4.e6;
    // Allow an extra rounding per projected word and a final binary64 division.
    constexpr double relativeTolerance = 5. * std::numeric_limits<double>::epsilon();
    const auto density = mass / sample.volumeCubicMeters;
    requireSimulationCondition(
        failures,
        profile.at("portions").size() == 1 && portion.at("material") == material && portion.at("version") == 1 &&
            portion.at("exactBalance") == world::encodeBalance(balance) &&
            portion.at("componentMassesKilograms") == nlohmann::json{{material, portion.at("massKilograms")}},
        description);
    requireSimulationNear(failures, description, profile.at("densityKilogramsPerCubicMeter"), density,
                          relativeTolerance * density, "kg/m³");
    const double tolerance = relativeTolerance * specificEnergy;
    requireSimulationNear(failures, description, profile.at("specificInternalEnergyJoulesPerKilogram"), specificEnergy,
                          tolerance, "J/kg");
    const auto deviation = profile.value(deviationField, std::numeric_limits<double>::quiet_NaN());
    requireSimulationNear(failures, description, deviation, specificEnergy - reference, tolerance, "J/kg");
    requireSimulationCondition(failures, std::abs(deviation) <= 131'072. + tolerance,
                               "Point energy must remain within 131072 J/kg of the material reference");
}

void checkLocalDeviation(int& failures, const std::shared_ptr<const world::WorldGrid>& grid) {
    // A version without a reference surrounds two small, separate silicate parcels.
    auto inventory = std::make_shared<world::MaterialInventory>(
        world::makeInventory(grid, {{{"silicate", 2}, "bulk"}, {{"silicate", 1}, "bulk"}}, {{{{"silicate", 1.}}}},
                             {"probe fixture"})
            .value());
    const auto direction = grid->cellDirections.at(2681);
    const auto cube = world::probeCube(*grid, direction, 750.);
    const auto root = world::sampleVolume(*grid, {}, direction, 750.).value().address;
    const auto portion = [&](unsigned version, double energy) {
        return world::MaterialContribution{{"silicate", version}, {world::makeBalance(1., energy).value(), 0, 0, root}};
    };
    const std::array portions{portion(2, 4.e6), portion(1, 4.e6 + 32768.), portion(1, 4.e6 - 32768.)};
    const world::MaterialLayout layout{
        cube.centerMeters, cube.axes, {{0}}, {{{}, .5, {{1}}}, {{0., 0., -1.}, .5, {{2}}}}};
    if (!world::assignMaterial(*inventory, root, portions) || !world::assignLayout(*inventory, root, layout)) {
        requireSimulationCondition(failures, false, "Place two separate parcels inside one probe volume");
        return;
    }
    const auto read = [&](double depth) {
        return planet::describeVolume({inventory}, direction, depth, 3, 2).at("materialProfile");
    };
    const auto background = read(752.);
    requireSimulationCondition(failures,
                               background.at("specificInternalEnergyJoulesPerKilogram") == 4.e6 &&
                                   !background.contains(deviationField),
                               "An unknown identity version keeps its point energy without a reference");
    for (const double depth : {750., 751.}) {
        const auto profile = read(depth);
        const double expected = depth == 750. ? 32768. : -32768.;
        requireSimulationCondition(failures, profile.at("ownerSpecificInternalEnergyJoulesPerKilogram") == 4.e6,
                                   "Both probes share the same owner mean of 4 MJ/kg");
        // Each one-kilogram parcel has an integral, exactly representable energy.
        requireSimulationCondition(failures, profile.at(deviationField) == expected,
                                   depth == 750. ? "Silicate at 750 m reads +32768 J/kg"
                                                 : "Silicate at 751 m reads -32768 J/kg");
    }
}

void checkRadialCuts(int& failures, const world::WorldGrid& grid) {
    // At this radius the metric allowance is 28.293 nm. These two rays
    // previously rounded to different planes at the same core depth.
    for (const auto cell : {11u, 2681u}) {
        for (unsigned index = 0; index < 3; ++index) {
            const double cutDepth = grid.planetRadiusMeters - grid.sphericalRadiiMeters[index];
            const auto plane = [&](double offset) {
                return world::sampleVolume(grid, {}, grid.cellDirections.at(cell), cutDepth + offset)
                    .value()
                    .address.root[2];
            };
            const auto outerPlane = grid.transitionIntervals + index;
            const auto description = "Cell " + std::to_string(cell) + " at spherical boundary " +
                                     std::to_string(index) +
                                     " selects the outer plane 28 nm inside, the inner one at 30 nm";
            requireSimulationCondition(failures, plane(28.e-9) == outerPlane && plane(30.e-9) == outerPlane - 1,
                                       description.c_str());
        }
        requireSimulationCondition(
            failures,
            world::sampleVolume(grid, {}, grid.cellDirections.at(cell), 2891000.0000000284).value().address.root[2] ==
                grid.transitionIntervals - 1,
            "The same core depth selects metal for rays 11 and 2681 just beyond projection roundoff");
    }
}

} // namespace

int runPlanetProbeTests() {
    int failures = 0;
    const auto initial = planet::initializePlanet().value();
    const auto& source = *initial.materials;
    const auto& grid = *initial.grid;
    checkRadialCuts(failures, grid);
    checkLocalDeviation(failures, initial.grid);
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
    checkStoredProfile(failures, *source.inventory, sample, profile, "silicate",
                       "Refined silicate profile at cell 2681, depth 750 m");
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
        const auto location = world::sampleVolume(grid, {}, grid.cellDirections.at(cell), depth).value();
        checkStoredProfile(failures, *source.inventory, location, stock, material, description);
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
    auto original = planet::describeVolume(source, direction, depthMeters).at("materialProfile");
    original["scope"] = "containing-volume";
    requireSimulationCondition(
        failures, original == profile && planet::describeVolume(source, direction, depthMeters, 3, 2, probe) == volume,
        "Interleaved cuts and refinements preserve the same point energy and exact stock");
    auto control = std::make_shared<world::MaterialInventory>(world::makeInventory(initial.grid, {}, {}, {}).value());
    const auto unassigned = planet::describeVolume({control}, direction, depthMeters, 3, 2, probe);
    const auto& unknownVoxel = unassigned.at("voxel");
    const auto& share = unknownVoxel.at("shares").at(0);
    requireSimulationCondition(
        failures,
        unassigned.at("materialProfile").at("state") == "unavailable" &&
            !unassigned.at("materialProfile").contains("specificInternalEnergyJoulesPerKilogram") &&
            !unassigned.at("materialProfile").contains("ownerSpecificInternalEnergyJoulesPerKilogram") &&
            !unassigned.at("materialProfile").contains(deviationField) &&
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
            !empty.at("materialProfile").contains("ownerSpecificInternalEnergyJoulesPerKilogram") &&
            !empty.at("materialProfile").contains(deviationField) &&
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
