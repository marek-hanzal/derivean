#include "SimulationTestSupport.hpp"
#include "fault-survey/schema/FaultSurvey.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet-probe/fn/DescribeVolume.hpp"
#include "planet/constant/PlanetConstants.hpp"

#include <memory>
#include <utility>

namespace derivean::simulation::test {
namespace {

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
        // Projecting the ray back onto the sphere shortens 2 m by less than 1 pm.
        requireSimulationNear(failures, "Signed normal offset at depth 10 m", beside.at("signedPlaneDistanceMeters"),
                              offset, 1.e-12, "m");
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
    const auto before = world::subtractVectors(origin, world::scaleVector(strike, 8.));
    const auto after = world::addVectors(origin, world::scaleVector(strike, 8.));
    const auto first = world::locateSurfaceCell(grid, before);
    const auto second = world::locateSurfaceCell(grid, after);
    const auto panelSize = grid.panelWidth * grid.panelWidth;
    requireSimulationCondition(failures, first / panelSize == 0 && second / panelSize == 2,
                               "Eight metres either side of the positive X to positive Y panel seam");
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
                              .lengthMeters = 40.,
                              .depthMeters = 30.,
                              .openingMeters = 2.,
                              .tensileFailure = true});
    survey->tracesByCell.at(first) = {0};
    survey->tracesByCell.at(second) = {0};
    slipped.faultSurvey = survey;
    const auto left = planet::describeVolume(slipped, before, 10.).at("faults");
    const auto right = planet::describeVolume(slipped, after, 10.).at("faults");
    requireSimulationCondition(
        failures,
        left.at("cellIndex") == first && right.at("cellIndex") == second && left.at("depthBelowSurfaceMeters") == 13. &&
            right.at("depthBelowSurfaceMeters") == 7. && left.at("traces") == right.at("traces") &&
            right.at("traces").at(0).at("cellIndex") == first && right.at("traces").at(0).at("insideOpening"),
        "The same open trace reaches two exact seam rays, 13 m and 7 m below their own surfaces");
    const auto slice = [&](world::Vector3Double direction, double depth) {
        return planet::describeVolume(slipped, direction, depth)
            .at("faults")
            .at("traces")
            .at(0)
            .at("atDepth")
            .get<bool>();
    };
    requireSimulationCondition(failures,
                               slice(before, 0.) && !slice(after, 0.) && !slice(before, 30.) && slice(after, 30.),
                               "Both depth limits follow local relief in the crossed column");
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
