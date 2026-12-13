#include "SimulationTestSupport.hpp"
#include "planet-probe/fn/DescribeLava.hpp"
#include "planet/constant/PlanetConstants.hpp"

#include <limits>
#include <memory>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

constexpr world::Vector3Double outward{1., 0., 0.};
constexpr world::Vector3Double normal{0., 1., 0.};
constexpr world::Vector3Double strike{0., 0., 1.};
constexpr double radius = planet::planetReferenceRadiusMeters;
// The low counts disappear from the rounded 2^30 kg and 2^50 J projections.
constexpr world::QuantityCount mass = world::UnsignedCount{1} << 80u;
constexpr world::QuantityCount energy = world::UnsignedCount{1} << 82u;

nlohmann::json probeLava(const planet::PlanetMaterials& materials, std::uint32_t cell = 0) {
    auto volume = nlohmann::json::object();
    if (!planet::appendLava(volume, materials, cell)) {
        throw std::runtime_error("Lava probe rejected a valid column");
    }
    return volume.at("lava");
}

planet::LavaPulse secondPulse() {
    planet::LavaPulse pulse{.markerIndex = 4,
                            .cellIndex = 0,
                            .delivered = {5 * mass + 6, 12 * energy + 8},
                            .durationSeconds = 12.,
                            .liquidTemperatureKelvin = 1900.,
                            .groundTemperatureKelvin = 450.,
                            .densityKilogramsPerCubicMeter = 4000.,
                            .outletHeightMeters = -7.,
                            .gravityMetersPerSecondSquared = 9.,
                            .viscosityPascalSeconds = 50.,
                            .flowingDepthMeters = .75,
                            .cooling = {1200., 800., .25, .125, 950., 1100.},
                            .emittedEnergy = 2 * energy + 2,
                            .conductedEnergy = energy + 2,
                            .floorMass = mass + 2,
                            .drainedMass = mass + 1,
                            .receivingHeightMeters = {-8., -6., -10., -4., -3., -2., -1., 0.},
                            .speedMetersPerSecond = {2., 0., 3., 0., 0., 0., 0., 0.}};
    pulse.stationMass[1] = 3 * mass + 3;
    pulse.stationMass[11] = mass + 1;
    return pulse;
}

void checkPulse(int& failures, const nlohmann::json& pulse) {
    requireSimulationCondition(
        failures,
        pulse.at("markerIndex") == 4 && pulse.at("cellIndex") == 0 && pulse.at("durationSeconds") == 12. &&
            pulse.at("outletHeightMeters") == -7. && pulse.at("liquidTemperatureKelvin") == 1900. &&
            pulse.at("cooling").at("contactTemperatureKelvin") == 1100. &&
            pulse.at("cooling").at("emittedJoulesPerSquareMeter") == 1200. &&
            pulse.at("receivingHeightMeters") == secondPulse().receivingHeightMeters &&
            pulse.at("speedMetersPerSecond") == secondPulse().speedMetersPerSecond,
        "Second pulse preserves cooling and all eight signed heights and speeds in sector order");
    const auto& stations = pulse.at("stations");
    requireSimulationCondition(failures,
                               pulse.at("delivered").at("massCounts") == world::encodeCount(5 * mass + 6) &&
                                   pulse.at("floorMassCounts") == world::encodeCount(mass + 2) &&
                                   pulse.at("stationMassCounts") == world::encodeCount(4 * mass + 4) &&
                                   pulse.at("remainingEnthalpyCounts") == world::encodeCount(9 * energy + 4) &&
                                   pulse.at("drainedMassCounts") == world::encodeCount(mass + 1) &&
                                   stations.size() == 2 && stations.at(0).at("stationIndex") == 1 &&
                                   stations.at(1).at("stationIndex") == 11 &&
                                   stations.at(1).at("massCounts") == pulse.at("drainedMassCounts"),
                               "Drained mass already at station 11 is counted once in the new delivery");
}

void checkTotals(int& failures, const nlohmann::json& reading) {
    const auto& globe = reading.at("planet");
    requireSimulationCondition(failures,
                               globe.at("pulseCount") == 3 &&
                                   globe.at("delivered").at("massKilograms") == 10 * 0x1p30 &&
                                   globe.at("delivered").at("massCounts") == world::encodeCount(10 * mass + 14) &&
                                   globe.at("floorMassCounts") == world::encodeCount(3 * mass + 8) &&
                                   globe.at("roofMassCounts") == world::encodeCount(mass + 1) &&
                                   globe.at("stationMassCounts") == world::encodeCount(6 * mass + 5),
                               "Three pulses on two markers conserve even sub-binary64 mass tails");
    requireSimulationCondition(failures,
                               globe.at("delivered").at("energyCounts") == world::encodeCount(25 * energy + 20) &&
                                   globe.at("emittedEnergyCounts") == world::encodeCount(4 * energy + 5) &&
                                   globe.at("conductedEnergyCounts") == world::encodeCount(3 * energy + 6) &&
                                   globe.at("remainingEnthalpyCounts") == world::encodeCount(18 * energy + 9) &&
                                   globe.at("remainingEnthalpyJoules") == 18 * 0x1p50,
                               "Planetary emitted and conducted heat plus remaining enthalpy exactly match delivery");
    const auto& opening = reading.at("opening");
    const auto& previous = opening.at("deposits").at(0);
    requireSimulationCondition(
        failures,
        reading.at("byCell").at("pulseCount") == 2 &&
            reading.at("byCell").at("delivered").at("massCounts") == world::encodeCount(9 * mass + 9) &&
            opening.at("byCell").at("pulseCount") == 1 && opening.at("planet").at("pulseCount") == 2 &&
            previous.at("markerIndex") == 4 && previous.at("stations").size() == 1 &&
            previous.at("stations").at(0).at("massCounts") == world::encodeCount(2 * mass + 1) &&
            !previous.contains("surfaceHeightMeters"),
        "Track marker 4 across the panel crossing without projecting new terrain into the past");
}

void checkSite(int& failures, const nlohmann::json& site, const world::Terrain& terrain) {
    const auto section = world::terrainColumn(terrain, outward);
    requireSimulationCondition(
        failures,
        site.at("markerIndex") == 4 && site.at("cellIndex") == 0 &&
            site.at("directionUnit") == nlohmann::json{1., 0., 0.} && site.at("latitudeDegrees") == 0. &&
            site.at("longitudeDegrees") == 0. && site.at("normalUnit") == nlohmann::json{0., 1., 0.} &&
            site.at("strikeUnit") == nlohmann::json{0., 0., 1.} &&
            site.at("surfaceHeightMeters") == section.surfaceHeightMeters &&
            site.at("channel").at("fillMeters") == 2. && site.at("channel").at("gapMeters") == 3. &&
            site.at("channel").at("roofMeters") == 1. && site.at("gapVolumeCubicMeters") == 180.,
        "Published rift zero belongs to marker four, with radial terrain and equivalent channel cuts");
    const auto& stations = site.at("stations");
    const auto& center = stations.at(0);
    requireSimulationCondition(
        failures,
        stations.size() == 3 && center.at("stationIndex") == 0 && !center.contains("sector") &&
            center.at("directionUnit") == site.at("directionUnit") &&
            center.at("surfaceHeightMeters") == site.at("surfaceHeightMeters") && stations.at(1).at("sector") == 0 &&
            stations.at(1).at("latitudeDegrees") > 0. && stations.at(2).at("ring") == 1 &&
            stations.at(2).at("sector") == 2 && stations.at(2).at("longitudeDegrees") < 0.,
        "Only occupied stations, with positive rotation from the north normal towards west strike");
    for (std::size_t index = 1; index <= 2; ++index) {
        const auto& coordinates = stations.at(index).at("directionUnit");
        const world::Vector3Double direction{coordinates.at(0), coordinates.at(1), coordinates.at(2)};
        const auto chord = radius * world::computeVectorLength(world::subtractVectors(direction, outward));
        requireSimulationNear(failures, "Station chord for the first two rings", chord, index == 1 ? 32. : 64.,
                              radius * world::projectionRoundoff, "m");
    }
}

void checkRejections(int& failures, const planet::PlanetMaterials& materials, world::MaterialInventory& inventory,
                     planet::MantleFlow& flow) {
    const auto rejected = [&] {
        nlohmann::json volume{{"depthMeters", 1.}};
        return !planet::appendLava(volume, materials, 0) && volume == nlohmann::json{{"depthMeters", 1.}};
    };
    auto& local = inventory.magma.lava.back();
    ++local.stationMass.back();
    requireSimulationCondition(failures, rejected(), "An extra station count cannot pass through rounded kilograms");
    --local.stationMass.back();
    auto& remote = inventory.magma.lava.front();
    remote.conductedEnergy = remote.delivered.internalEnergy - remote.emittedEnergy + 1;
    requireSimulationCondition(failures, rejected(), "Remote negative remaining enthalpy invalidates the planet total");
    remote = flow.openingMagma.lava.front();
    remote.pulses = std::numeric_limits<std::uint64_t>::max();
    requireSimulationCondition(failures, rejected(), "Reject overflowing pulse count before publishing any reading");
    remote = flow.openingMagma.lava.front();
    remote.delivered.internalEnergy = std::numeric_limits<world::QuantityCount>::max();
    requireSimulationCondition(failures, rejected(), "Reject overflowing planetary energy");
    remote = flow.openingMagma.lava.front();
    flow.lavaPulses.front().cellIndex = 5;
    requireSimulationCondition(failures, rejected(), "A pulse cannot silently stay in the former host");
    flow.lavaPulses.front() = secondPulse();
    flow.lavaPulses.front().speedMetersPerSecond.back() = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, rejected(), "A non-finite speed cannot masquerade as an unavailable value");
}

} // namespace

int runLavaProbeTests() {
    int failures{};
    auto inventory = std::make_shared<world::MaterialInventory>();
    inventory->grid = world::buildWorldGrid(1, planet::referenceRadiiMeters, radius);
    planet::PlanetMaterials materials{.inventory = inventory};
    auto initial = nlohmann::json::object();
    requireSimulationCondition(failures, planet::appendLava(initial, materials, 0) && initial.empty(),
                               "No lava readings before transport exists");
    auto flow = std::make_shared<planet::MantleFlow>();
    materials.mantleFlow = flow;
    flow->start = {1.e17, .125};
    flow->durationSeconds = 240.;
    const auto beforeMarkers = probeLava(materials);
    auto faults = std::make_shared<planet::FaultState>();
    faults->markers.resize(inventory->grid->totalCellCount);
    faults->markers[1] = {.direction = {0., 0., -1.}, .normal = normal};
    faults->markers[4] = faults->markers[1];
    flow->openingFaults = std::make_shared<planet::FaultState>(*faults);
    faults->markers[4].direction = outward;
    flow->faults = faults;
    const auto quiet = probeLava(materials);
    requireSimulationCondition(failures,
                               quiet == beforeMarkers && quiet.at("pulses").empty() && quiet.at("deposits").empty() &&
                                   quiet.at("planet").at("pulseCount") == 0 && !quiet.at("intervalClosed"),
                               "A partial interval with no delivery reports empty observations");
    const world::MaterialFrame frame{{radius, 0., 0.}, {normal, strike, outward}};
    const world::TerrainRift rift{4, frame, 20., 1., 1., 10., 0., 20., 5., {2., 3., 1.}};
    inventory->terrain = world::buildTerrain(*inventory->grid, {}, {rift});
    if (!inventory->terrain) {
        throw std::runtime_error("Failed to build test channel");
    }
    world::LavaDeposit previous{4,        1,   {4 * mass + 3, 10 * energy + 9}, energy + 2, energy + 3, mass + 1,
                                mass + 1, 180.};
    previous.stationMass[0] = 2 * mass + 1;
    const world::LavaDeposit remote{1, 1, {mass + 5, 3 * energy + 3}, energy + 1, energy + 1, mass + 5};
    flow->openingMagma.lava = {remote, previous};
    flow->lavaPulses = {secondPulse()};
    world::LavaDeposit current{
        4, 2, {9 * mass + 9, 22 * energy + 17}, 3 * energy + 4, 2 * energy + 5, 2 * mass + 3, mass + 1, 180.};
    current.stationMass = {2 * mass + 1, 3 * mass + 3};
    current.stationMass[11] = mass + 1;
    inventory->magma.lava = {remote, current};
    const auto reading = probeLava(materials);
    requireSimulationCondition(failures,
                               nlohmann::json::parse(reading.dump()) == reading && !reading.at("intervalClosed") &&
                                   reading.at("start") ==
                                       nlohmann::json{{"epochSeconds", 1.e17}, {"localSeconds", .125}} &&
                                   reading.at("durationSeconds") == 240. && reading.at("massFractionBits") == 50 &&
                                   reading.at("energyFractionBits") == 32 && reading.at("pulses").size() == 1,
                               "Split clock, partial interval and exact units survive the wire format");
    checkTotals(failures, reading);
    checkPulse(failures, reading.at("pulses").at(0));
    checkSite(failures, reading.at("deposits").at(0), *inventory->terrain);
    flow->closedIntervalInputCounts = {1};
    const auto other = probeLava(materials, 5);
    requireSimulationCondition(failures,
                               other.at("intervalClosed") && other.at("planet") == reading.at("planet") &&
                                   other.at("pulses").empty() && other.at("deposits").size() == 1 &&
                                   other.at("deposits").at(0).at("markerIndex") == 1 &&
                                   other.at("opening").at("deposits").size() == 1,
                               "The former host sees only its own marker and the same closed planetary accounts");
    const auto stored = probeLava({inventory});
    requireSimulationCondition(failures,
                               stored.at("planet") == reading.at("planet") && !stored.contains("byCell") &&
                                   !stored.contains("opening") && !stored.contains("intervalClosed"),
                               "An inventory alone can give totals without inventing locations or an interval");
    inventory->terrain.reset();
    faults->markers[4].direction = world::normalizeVector({1., 1., 0.});
    faults->markers[4].normal = world::normalizeVector({-1., 1., 0.});
    const auto crossing = probeLava(materials);
    const auto& seam = crossing.at("deposits").at(0);
    requireSimulationCondition(failures,
                               seam.at("cellIndex") == 0 && seam.at("stations").at(1).at("cellIndex") == 2 &&
                                   !seam.contains("surfaceHeightMeters") && !seam.contains("channel") &&
                                   crossing.at("byCell") == reading.at("byCell"),
                               "A station on the next panel keeps the marker account and has no invented terrain");
    checkRejections(failures, materials, *inventory, *flow);
    return failures;
}

} // namespace derivean::simulation::test
