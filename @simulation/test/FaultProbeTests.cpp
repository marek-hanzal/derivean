// 294 lines. One shared planet fixture checks the fault probe from material ownership to displaced wall rays.
#include "SimulationTestSupport.hpp"
#include "fault-survey/fn/IndexFaults.hpp"
#include "fault-survey/schema/FaultSurvey.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet-probe/fn/DescribeVolume.hpp"
#include "planet/constant/PlanetConstants.hpp"

#include <limits>
#include <memory>
#include <utility>

namespace derivean::simulation::test {
namespace {

void checkInvalidRays(int& failures, const planet::FaultSurvey& survey, std::uint32_t cell) {
    const auto unavailable = [&](world::Vector3Double point, double depth = 1.) {
        return planet::describeFaults(survey, survey.tracesByCell.size(), cell, point, depth, 0.).is_null();
    };
    if (!survey.tracesByCell.at(cell).empty()) {
        requireSimulationCondition(failures,
                                   unavailable({0., 1., 0.}) && unavailable({-1., 0., 0.}) &&
                                       unavailable({std::numeric_limits<double>::epsilon(), 1., 0.}),
                                   "Parallel, opposite and unresolved grazing rays have no tangent intersection");
    }
    requireSimulationCondition(failures,
                               unavailable({}) && unavailable({std::numeric_limits<double>::infinity(), 0., 0.}) &&
                                   unavailable({1., 0., 0.}, std::numeric_limits<double>::quiet_NaN()),
                               "Zero rays and non-finite points or depths invalidate even an empty column reading");
}

void checkOpening(int& failures, const planet::PlanetMaterials& source) {
    const auto& grid = *source.inventory->grid;
    const world::Vector3Double up{1., 0., 0.};
    const auto cell = world::locateSurfaceCell(grid, up);
    const auto radius = grid.planetRadiusMeters;
    const world::MaterialFrame frame{{radius, 0., 0.}, {{{0., 1., 0.}, {0., 0., 1.}, up}}};
    const planet::FaultTrace opened{.markerIndex = 7,
                                    .cellIndex = cell,
                                    .firstFailure = {1.e17, .125},
                                    .frame = frame,
                                    .lengthMeters = 40.,
                                    .depthMeters = 30.,
                                    .openingMeters = 2.,
                                    .strikeSlipMeters = -4.,
                                    .verticalSlipMeters = 6.,
                                    .accumulatedSlipMeters = 12.,
                                    .normalStressPascals = 0.,
                                    .strikeStressPascals = -5.,
                                    .verticalStressPascals = 9.,
                                    .tensileFailure = true,
                                    .shearFailure = true};
    const planet::FaultTrace closed{.markerIndex = 2,
                                    .cellIndex = cell,
                                    .firstFailure = {1.e17, .25},
                                    .frame = frame,
                                    .lengthMeters = 32.,
                                    .depthMeters = 15.,
                                    .normalStressPascals = 2500.,
                                    .tensileFailure = true};
    auto survey = std::make_shared<planet::FaultSurvey>(*source.faultSurvey);
    survey->traces = {closed, opened};
    survey->tracesByCell.at(cell) = {1, 0};
    checkInvalidRays(failures, *survey, cell);
    checkInvalidRays(failures, *source.faultSurvey, cell);
    auto fractured = source;
    fractured.faultSurvey = survey;
    const auto intact = planet::describeVolume(source, up, 10.);
    auto volume = planet::describeVolume(fractured, up, 10.);
    const auto reading = volume.at("faults");
    volume.erase("faults");
    auto control = intact;
    control.erase("faults");
    requireSimulationCondition(failures, volume == control && intact.at("faults").at("traces").empty(),
                               "An opening changes no voxel, material owner or balance at depth 10 m");
    requireSimulationCondition(failures,
                               reading.at("cellIndex") == cell && reading.at("depthBelowSurfaceMeters") == 10. &&
                                   reading.at("pointMeters") == volume.at("voxel").at("centerMeters") &&
                                   planet::describeVolume(fractured, up, 10., 2, 1, {.yawDegrees = 37.}).at("faults") ==
                                       reading,
                               "A rotated voxel and private refinements preserve the same fault probe");
    const auto& traces = reading.at("traces");
    const auto& first = traces.at(0);
    const auto& second = traces.at(1);
    requireSimulationCondition(
        failures,
        traces.size() == 2 && first.at("markerIndex") == 7 && second.at("markerIndex") == 2 &&
            first.at("cellIndex") == cell && first.at("tensileFailure") && first.at("shearFailure") &&
            first.at("firstFailure") == nlohmann::json{{"epochSeconds", 1.e17}, {"localSeconds", .125}},
        "Keep index order, both failure modes and a sub-second offset at epoch 1e17 s");
    requireSimulationCondition(failures,
                               first.at("lengthMeters") == 40. && first.at("depthMeters") == 30. &&
                                   first.at("openingMeters") == 2. && first.at("strikeSlipMeters") == -4. &&
                                   first.at("verticalSlipMeters") == 6. && first.at("accumulatedSlipMeters") == 12. &&
                                   first.at("strikeStressPascals") == -5. && first.at("verticalStressPascals") == 9. &&
                                   first.at("atDepth") && first.at("insideOpening") &&
                                   first.at("signedPlaneDistanceMeters") == 0.,
                               "At the mid-plane 10 m down, both displaced walls overlap");
    requireSimulationCondition(
        failures,
        first.at("originMeters") == nlohmann::json{radius, 0., 0.} &&
            first.at("axes") == nlohmann::json{{0., 1., 0.}, {0., 0., 1.}, {1., 0., 0.}} &&
            first.at("firstWallTopMeters") == nlohmann::json{{radius - 3., -1., -18.}, {radius - 3., -1., 22.}} &&
            first.at("secondWallTopMeters") == nlohmann::json{{radius + 3., 1., -22.}, {radius + 3., 1., 18.}},
        "Planet axes carry the signed relative wall shift (+6, +2, -4) m");
    const auto direction = [&](double normal, double strike) {
        return planet::describeCoordinates(world::normalizeVector({radius, normal, strike}));
    };
    requireSimulationCondition(
        failures,
        first.at("firstWallTopDirections") == nlohmann::json{direction(-1., -18.), direction(-1., 22.)} &&
            first.at("secondWallTopDirections") == nlohmann::json{direction(1., -22.), direction(1., 18.)},
        "The wall rays include the strike and opening, with the six-metre vertical slip carried only by depth");
    requireSimulationCondition(failures,
                               second.at("normalStressPascals") == 2500. && second.at("atDepth") &&
                                   second.at("firstWallTopMeters") == second.at("secondWallTopMeters") &&
                                   !second.at("insideOpening") && !second.at("shearFailure"),
                               "A closed trace retains its normal stress without any offset or gap");
    const auto probe = [&](double normal, double strike, double depth) {
        const world::Vector3Double direction{radius - depth, normal, strike};
        return planet::describeVolume(fractured, direction, depth).at("faults").at("traces").at(0);
    };
    for (double offset : {-2., 2.}) {
        const auto beside = probe(offset, 0., 10.);
        requireSimulationCondition(failures, beside.at("atDepth") && !beside.at("insideOpening"),
                                   "The same cell contains rays outside the two-metre opening");
        // Similar triangles from radius - 10 m to the tangent plane. The axis-aligned
        // normal has no large components to cancel, so 1 pm covers binary64 rounding.
        requireSimulationNear(failures, "Signed tangent offset at depth 10 m", beside.at("signedPlaneDistanceMeters"),
                              offset * radius / (radius - 10.), 1.e-12, "m");
    }
    requireSimulationCondition(failures,
                               !probe(0., 19., 10.).at("insideOpening") && !probe(0., 0., 1.).at("insideOpening"),
                               "Slip leaves just one wall at strike +19 m or depth 1 m");
    requireSimulationCondition(failures,
                               !probe(0., 0., -1.).at("atDepth") && probe(0., 0., 0.).at("atDepth") &&
                                   probe(0., 0., 30.).at("atDepth") && !probe(0., 0., 31.).at("atDepth") &&
                                   !probe(0., 0., 31.).at("insideOpening"),
                               "The trace reaches from the local surface to 30 m, inclusive");
    const auto unavailable = [&](planet::FaultSurvey incomplete) {
        auto damaged = fractured;
        damaged.faultSurvey = std::make_shared<const planet::FaultSurvey>(std::move(incomplete));
        const auto invalid = planet::describeVolume(damaged, up, 10.);
        return invalid.at("faults").is_null() && invalid.at("voxel") == intact.at("voxel");
    };
    auto damaged = *survey;
    damaged.tracesByCell.at(cell).push_back(2);
    requireSimulationCondition(failures, unavailable(damaged) && unavailable({}),
                               "An invalid index or incomplete survey gives neither intact rock nor a partial list");
    damaged = *survey;
    damaged.traces.at(0).frame.originMeters = {};
    requireSimulationCondition(failures, unavailable(damaged), "A tangent plane at the planet centre has no inverse");
    damaged.traces.at(0).frame.originMeters = {0., radius, 0.};
    requireSimulationCondition(failures, unavailable(damaged), "The material up axis must point out along the marker");
    damaged = *survey;
    damaged.traces.at(0).openingMeters = -1.;
    requireSimulationCondition(failures, unavailable(damaged),
                               "A negative opening rejects the local fault reading without losing the voxel");
}

void checkSeam(int& failures, const planet::PlanetMaterials& source) {
    auto inventory = std::make_shared<world::MaterialInventory>(*source.inventory);
    const auto& grid = *inventory->grid;
    const auto up = world::normalizeVector({1., 1., 0.});
    const world::Vector3Double strike{-up.coordinateY, up.coordinateX, 0.};
    const auto origin = world::scaleVector(up, grid.planetRadiusMeters + 3.);
    const auto before = world::subtractVectors(origin, world::scaleVector(strike, 100000.));
    const auto after = world::addVectors(origin, world::scaleVector(strike, 100000.));
    const auto first = world::locateSurfaceCell(grid, before);
    const auto second = world::locateSurfaceCell(grid, after);
    const auto panelSize = grid.panelWidth * grid.panelWidth;
    requireSimulationCondition(failures, first / panelSize == 0 && second / panelSize == 2,
                               "100 km either side of the positive X to positive Y panel seam");
    inventory->surfaceDisplacementsMeters.resize(grid.totalCellCount);
    inventory->surfaceDisplacementsMeters.at(first) = 3.;
    inventory->surfaceDisplacementsMeters.at(second) = -3.;
    auto slipped = source;
    slipped.inventory = inventory;
    const auto step = planet::describeVolume(slipped, after, 0.);
    requireSimulationCondition(failures,
                               step.at("surfaceHeightMeters") == -3. && step.at("faults").at("traces").empty(),
                               "A six-metre relief step alone leaves the fault list empty");

    auto survey = std::make_shared<planet::FaultSurvey>(*source.faultSurvey);
    survey->traces.push_back({.markerIndex = 4,
                              .cellIndex = first,
                              .frame = {origin, {{{0., 0., -1.}, strike, up}}},
                              .lengthMeters = 207307.,
                              .depthMeters = 25.193,
                              .openingMeters = 11.605,
                              .tensileFailure = true});
    requireSimulationCondition(failures, planet::indexFaults(grid, *survey), "Index the long trace across the seam");
    slipped.faultSurvey = survey;
    const auto left = planet::describeVolume(slipped, before, 10.).at("faults");
    const auto right = planet::describeVolume(slipped, after, 10.).at("faults");
    requireSimulationCondition(
        failures,
        left.at("cellIndex") == first && right.at("cellIndex") == second && left.at("depthBelowSurfaceMeters") == 13. &&
            right.at("depthBelowSurfaceMeters") == 7. && left.at("traces") == right.at("traces") &&
            right.at("traces").at(0).at("cellIndex") == first,
        "The same trace reaches two exact seam rays, 13 m and 7 m below their own surfaces");
    requireSimulationCondition(failures, left.at("traces").at(0).at("insideOpening"),
                               "At strike -100 km and depth 13 m the ray is inside the 11.605 m gap");
    requireSimulationCondition(failures, right.at("traces").at(0).at("insideOpening"),
                               "At strike +100 km and depth 7 m the ray is inside the 11.605 m gap");
    const auto probe = [&](world::Vector3Double direction, double depth) {
        return planet::describeVolume(slipped, direction, depth).at("faults").at("traces").at(0);
    };
    for (const auto* field : {"atDepth", "insideOpening"}) {
        requireSimulationCondition(failures,
                                   probe(before, 0.).at(field) && !probe(after, 0.).at(field) &&
                                       !probe(before, 25.).at(field) && probe(after, 25.).at(field),
                                   "Both slice and clearance follow local relief above and below the seam");
    }
    const auto& trace = survey->traces.front();
    const auto inside = [&](double along, double across) {
        const auto ray = world::addVectors(origin, world::scaleVector(strike, along));
        return probe(world::addVectors(ray, {0., 0., -across}), 10.).at("insideOpening").get<bool>();
    };
    const double halfLength = trace.lengthMeters * .5;
    const double halfOpening = trace.openingMeters * .5;
    for (double sign : {-1., 1.}) {
        requireSimulationCondition(failures,
                                   inside(sign * (halfLength - .01), 0.) && !inside(sign * halfLength, 0.) &&
                                       !inside(sign * (halfLength + .01), 0.),
                                   "The finite wall ends exclude the rim and points one centimetre past it");
        requireSimulationCondition(failures,
                                   inside(100000., sign * (halfOpening - .01)) &&
                                       !inside(100000., sign * halfOpening) &&
                                       !inside(100000., sign * (halfOpening + .01)),
                                   "At 100 km the surface rays resolve one centimetre on either side of each wall");
    }
    // Seed 42, marker 3661 at 4.568 Gyr. Restoring local depth after
    // subtraction can round a selected endpoint out of the closed interval.
    inventory->surfaceDisplacementsMeters.at(first) = 2.3343733063200727;
    survey->traces.front().depthMeters = 25.193050027789138;
    constexpr double base = 22.858676721469067;
    const auto at = [&](double depth) {
        return probe(before, depth).at("atDepth").get<bool>();
    };
    requireSimulationCondition(failures, at(std::nextafter(base, 0.)) && at(base) && !at(std::nextafter(base, 30.)),
                               "Select the exact base and distinguish adjacent depths");
}

void checkUnavailableSupport(int& failures, const planet::PlanetMaterials& source) {
    auto inventory = std::make_shared<world::MaterialInventory>(*source.inventory);
    const auto& grid = *inventory->grid;
    const auto direction = grid.cellDirections.at(0);
    const auto root = world::sampleVolume(grid, {}, direction, 750.).value().address;
    auto refined = source;
    refined.inventory = inventory;
    requireSimulationCondition(
        failures, refined.network && world::splitVolume(grid, inventory->partition, root, world::Division::Depth),
        "Refine the production stock at cell 0 with the mantle network present");
    const auto volume = planet::describeVolume(refined, direction, 750.);
    requireSimulationCondition(failures,
                               volume.contains("voxel") && volume.contains("silicateStrength") &&
                                   volume.at("faults").at("traces").empty() && !volume.contains("shellThicknessMeters"),
                               "Cell 0 at 750 m retains the point probe when support cannot integrate a partition");
}

} // namespace

int runFaultProbeTests() {
    int failures{};
    const auto grid = world::buildWorldGrid(11, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    const auto inventory =
        std::make_shared<world::MaterialInventory>(planet::makeInitialInventory(grid, std::nullopt).value());
    const auto profile =
        std::make_shared<planet::HydrostaticProfile>(planet::deriveHydrostaticProfile(*inventory).value());
    auto survey = std::make_shared<planet::FaultSurvey>();
    survey->tracesByCell.resize(grid->totalCellCount);
    const planet::PlanetMaterials source{.inventory = inventory,
                                         .hydrostaticProfile = profile,
                                         .network = planet::buildMantleNetwork(*grid, *profile),
                                         .faultSurvey = survey};
    const auto direction = grid->cellDirections.at(0);
    requireSimulationCondition(
        failures,
        !planet::describeVolume({inventory}, direction, 750.).contains("faults") &&
            planet::describeVolume({.inventory = inventory, .faultSurvey = survey}, direction, 750.)
                .at("faults")
                .at("traces")
                .empty(),
        "Distinguish no survey from an intact column even without hydrostatics");
    checkUnavailableSupport(failures, source);
    checkOpening(failures, source);
    checkSeam(failures, source);
    return failures;
}

} // namespace derivean::simulation::test
