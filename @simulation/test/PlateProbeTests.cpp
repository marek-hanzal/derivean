#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet-probe/fn/DescribeVolume.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "plate-contact/fn/PlateContact.hpp"
#include "world-grid/fn/Panel.hpp"

#include <algorithm>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

void checkPlateDepth(int& failures, const planet::PlanetMaterials& materials, const planet::MantleEdge& edge) {
    const auto& grid = *materials.inventory->grid;
    const auto probe = [&](std::uint32_t cell, double depth) {
        return planet::describeVolume(materials, grid.cellDirections.at(cell), depth).at("plates");
    };
    const auto raised = probe(edge.first, -2.);
    const auto& surface = raised.at("surface");
    requireSimulationCondition(
        failures,
        raised.at("cellIndex") == edge.first && raised.at("region") == 0 && raised.at("connectedFraction") == .75 &&
            raised.at("fracturedThicknessFraction") == .25 && raised.at("stressPascals") == 3456. &&
            raised.at("durationSeconds") == 12. &&
            raised.at("start") == nlohmann::json{{"epochSeconds", 1.e17}, {"localSeconds", .125}},
        "Region zero, mechanical measurements and both clock words belong to one admitted interval");
    requireSimulationCondition(failures,
                               surface == raised.at("layer") && surface.at("silicateLayer") == 3 &&
                                   surface.at("radiusMeters") == grid.planetRadiusMeters &&
                                   surface.at("tangentVelocityMetersPerSecond") == nlohmann::json{0., 0., -2.} &&
                                   surface.at("tangentSpeedMetersPerSecond") == 2. &&
                                   surface.at("tangentDirectionUnit") == nlohmann::json{0., 0., -1.},
                               "At +2 m inside +3 m relief the top stock moves along negative Z at 2 m/s");
    requireSimulationCondition(
        failures,
        probe(edge.first, -3.).at("layer").is_null() && probe(edge.first, -4.).at("layer").is_null() &&
            probe(edge.second, 2.).at("layer").is_null() && probe(edge.second, 3.).at("layer").is_null() &&
            probe(edge.second, 4.).at("layer").at("silicateLayer") == 3,
        "Both +3 m and -3 m free surfaces exclude the upper endpoint and include rock one metre below it");
    const auto& direction = grid.cellDirections.at(edge.first);
    requireSimulationCondition(
        failures, planet::describeVolume(materials, direction, -2., 2, 1, {.yawDegrees = 31.}).at("plates") == raised,
        "Private volume cuts and voxel rotation preserve the published column and its stock motion");
    const auto depth = grid.planetRadiusMeters - planet::metalBoundaryRadiusMeters;
    const auto deep = probe(edge.first, depth);
    const auto& layer = deep.at("layer");
    requireSimulationCondition(
        failures,
        deep.at("surface") == surface && layer.at("silicateLayer") == 0 &&
            layer.at("tangentVelocityMetersPerSecond") == nlohmann::json{0., 0., 5.} &&
            layer.at("tangentSpeedMetersPerSecond") == 5. &&
            layer.at("tangentDirectionUnit") == nlohmann::json{0., 0., 1.} &&
            layer.at("angularVelocityRadiansPerSecond") == nlohmann::json{1.e-6, -2.e-6, 0.} &&
            layer.at("outwardVelocityMetersPerSecond") == -4. && layer.at("strainRatePerSecond") == 1.e-12,
        "On the metal boundary the deepest silicate stock has independent tangential, radial and angular motion");
    for (double below : {depth + .125, grid.planetRadiusMeters}) {
        const auto metal = probe(edge.first, below);
        requireSimulationCondition(failures, metal.at("layer").is_null() && metal.at("surface") == surface,
                                   "Metal and the origin retain the column but have no local silicate reading");
    }
    const auto still = probe(edge.first, 200000.).at("layer");
    requireSimulationCondition(failures,
                               still.at("silicateLayer") == 2 && still.at("tangentSpeedMetersPerSecond") == 0. &&
                                   still.at("tangentDirectionUnit").is_null(),
                               "A stationary layer has zero speed and no direction");
}

void checkPlateEdge(int& failures, const planet::PlanetMaterials& materials, const planet::PlateInterface& contact) {
    const auto& grid = *materials.inventory->grid;
    const auto& [edge, geometry, motion] = contact;
    const auto first = planet::describeVolume(materials, grid.cellDirections[edge.first], 5.).at("plates");
    const auto second = planet::describeVolume(materials, grid.cellDirections[edge.second], 5.).at("plates");
    const auto& shared = first.at("interfaces").at(edge.firstSide);
    requireSimulationCondition(
        failures,
        first.at("interfaces").size() == 4 && second.at("interfaces").size() == 4 &&
            shared == second.at("interfaces").at(edge.secondSide) &&
            second.at("relativeVelocityConvention") == "secondMinusFirst" &&
            shared.at("firstCellIndex") == edge.first && shared.at("secondCellIndex") == edge.second &&
            shared.at("firstRegion") == 0 && shared.at("secondRegion") == second.at("region") &&
            second.at("region") == edge.second && shared.at("firstSide") == edge.firstSide &&
            shared.at("secondSide") == edge.secondSide,
        "The +X and +Y panels report the same ordered contact and regions on reciprocal local sides");
    requireSimulationCondition(
        failures,
        shared.at("pointMeters") ==
                planet::describeCoordinates(world::scaleVector(geometry.up, grid.planetRadiusMeters)) &&
            shared.at("upUnit") == planet::describeCoordinates(geometry.up) &&
            shared.at("normalUnit") == planet::describeCoordinates(geometry.normal) &&
            shared.at("strikeUnit") == planet::describeCoordinates(geometry.strike) &&
            shared.at("firstVelocityMetersPerSecond") ==
                planet::describeCoordinates(motion.firstVelocityMetersPerSecond) &&
            shared.at("secondVelocityMetersPerSecond") ==
                planet::describeCoordinates(motion.secondVelocityMetersPerSecond) &&
            shared.at("separationMetersPerSecond") == -2. && shared.at("slidingMetersPerSecond") == 3.,
        "One shared midpoint and oriented axes preserve 2 m/s convergence and positive 3 m/s slip");
    const auto& markers = second.at("markers");
    requireSimulationCondition(
        failures,
        first.at("markers").empty() && markers.size() == 2 && markers.at(0).at("markerIndex") == 7 &&
            markers.at(0).at("openingCellIndex") == edge.first && markers.at(0).at("cellIndex") == edge.second &&
            markers.at(0).at("openingDirectionUnit") == planet::describeCoordinates(grid.cellDirections[edge.first]) &&
            markers.at(0).at("directionUnit") == planet::describeCoordinates(grid.cellDirections[edge.second]),
        "Marker 7 crossed a seam and is listed only in its destination, together with a second marker");
    requireSimulationCondition(
        failures,
        markers.at(1).at("markerIndex") == 9 && markers.at(1).at("openingDirectionUnit").is_null() &&
            markers.at(1).at("openingCellIndex").is_null() && !markers.at(1).at("directionUnit").is_null(),
        "Reconnection cannot supply an earlier position for marker 9");
}

} // namespace

int runPlateProbeTests() {
    int failures{};
    constexpr unsigned width = 11;
    const auto grid = world::buildWorldGrid(width, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto inventory =
        std::make_shared<world::MaterialInventory>(planet::makeInitialInventory(grid, std::nullopt).value());
    const auto network = planet::buildMantleNetwork(*grid, planet::deriveHydrostaticProfile(*inventory).value());
    if (!network) {
        throw std::runtime_error("Cannot build the small plate probe grid");
    }
    const auto count = grid->totalCellCount;
    const auto first = world::surfaceIndex(width, 0, width - 1, width / 2);
    const auto contactIndex = network->edgeBySide.at(first)[1];
    const auto edge = network->edges.at(contactIndex);
    inventory->surfaceDisplacementsMeters.resize(count);
    inventory->surfaceDisplacementsMeters.at(first) = 3.;
    inventory->surfaceDisplacementsMeters.at(edge.second) = -3.;
    auto flow = std::make_shared<planet::MantleFlow>();
    flow->start = {1.e17, .125};
    flow->durationSeconds = 12.;
    const planet::PlanetMaterials materials{.inventory = inventory, .mantleFlow = flow};
    const auto read = [&](std::uint32_t cell) {
        return planet::describeVolume(materials, grid->cellDirections.at(cell), 5.);
    };
    const auto control = read(first);
    const auto opposite = read(edge.second);
    requireSimulationCondition(
        failures,
        !control.contains("plates") &&
            !planet::describeVolume({inventory}, grid->cellDirections.at(first), 5.).contains("plates"),
        "No plate reading before flow or without a published survey");

    auto opening = std::make_shared<planet::FaultState>();
    opening->markers.resize(count);
    auto current = std::make_shared<planet::FaultState>(*opening);
    flow->openingFaults = opening;
    flow->faults = current;
    auto survey = std::make_shared<planet::PlateSurvey>();
    survey->markerOffsets.resize(count + 1);
    survey->columns.resize(count);
    survey->layers.resize(4 * count);
    for (std::size_t cell = 0; cell < count; ++cell) {
        survey->columns[cell].interfaces = network->edgeBySide.at(cell);
        const auto& radii = grid->sphericalRadiiMeters;
        for (std::size_t layer = 0; layer < 4; ++layer) {
            survey->layers[layer * count + cell].radiusMeters =
                layer == 3 ? grid->planetRadiusMeters : std::midpoint(radii[layer], radii[layer + 1]);
        }
    }
    for (const auto& pair : network->edges) {
        survey->interfaces.push_back({pair, planet::plateContactGeometry(*grid, pair).value(), {}});
    }
    flow->plateSurvey = survey;
    auto& surface = survey->layers.at(3 * count + first);
    surface.tangentVelocityMetersPerSecond = {0., 0., -2.};
    const auto molten = read(first).at("plates");
    requireSimulationCondition(failures,
                               molten.at("region").is_null() && molten.at("markers").empty() &&
                                   molten.at("surface").at("tangentSpeedMetersPerSecond") == 2. &&
                                   std::ranges::all_of(molten.at("interfaces"),
                                                       [](const auto& face) {
                                                           return face.at("firstRegion").is_null() &&
                                                                  face.at("secondRegion").is_null();
                                                       }),
                               "Accepted motion without any connected rock creates no fictitious regions or markers");

    survey->columns[first] = {0, .75, .25, 3456., network->edgeBySide.at(first)};
    survey->columns.at(edge.second).region = edge.second;
    auto& deep = survey->layers.at(first);
    deep.tangentVelocityMetersPerSecond = {0., 0., 5.};
    deep.angularVelocityRadiansPerSecond = {1.e-6, -2.e-6, 0.};
    deep.outwardVelocityMetersPerSecond = -4.;
    deep.strainRatePerSecond = 1.e-12;
    auto& contact = survey->interfaces.at(contactIndex);
    contact.motion = {
        {0., 0., 1.}, world::addVectors(world::scaleVector(contact.geometry.normal, -2.), {0., 0., 4.}), -2., 3.};
    opening->markers.at(7) = {.direction = grid->cellDirections[first], .lengthMeters = 1.};
    current->markers.at(7) = {.direction = grid->cellDirections[edge.second], .lengthMeters = 1.};
    const auto arrival =
        world::normalizeVector(world::addVectors(contact.geometry.up, grid->cellDirections[edge.second]));
    current->markers.at(9) = {.direction = arrival, .lengthMeters = 1.};
    opening->markers.at(5) = {.direction = grid->cellDirections[first], .lengthMeters = 1.};
    survey->markerIndices = {7, 9};
    std::fill(survey->markerOffsets.begin() + edge.second + 1, survey->markerOffsets.end(), 2);
    checkPlateDepth(failures, materials, edge);
    checkPlateEdge(failures, materials, contact);

    const auto unavailable = [&](std::uint32_t cell) {
        auto volume = read(cell);
        if (!volume.at("plates").is_null()) {
            return false;
        }
        volume.erase("plates");
        return volume == (cell == first ? control : opposite);
    };
    current->markers.at(9).direction = grid->cellDirections[first];
    requireSimulationCondition(failures, unavailable(edge.second),
                               "An arrival registered in the wrong cell invalidates the local reading");
    current->markers.at(9).direction = arrival;
    survey->markerIndices.back() = 7;
    requireSimulationCondition(failures, unavailable(edge.second),
                               "A repeated marker cannot be reported as two samples");
    survey->markerIndices.back() = count;
    requireSimulationCondition(failures, unavailable(edge.second), "An invalid index must not hide a missing marker");
    survey->markerIndices.back() = 9;
    survey->markerOffsets.at(edge.second + 1) = 3;
    requireSimulationCondition(failures, unavailable(edge.second),
                               "A local slice extending past the index is unavailable");
    survey->markerOffsets.at(edge.second + 1) = 2;
    contact.motion.firstVelocityMetersPerSecond.coordinateX = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, unavailable(first),
                               "An unrepresentable contact velocity cannot become a partial JSON vector");
    contact.motion.firstVelocityMetersPerSecond.coordinateX = 0.;
    survey->columns[first].interfaces[1] = 2 * count;
    requireSimulationCondition(failures, unavailable(first), "A missing interface invalidates only the plate reading");
    return failures;
}

} // namespace derivean::simulation::test
