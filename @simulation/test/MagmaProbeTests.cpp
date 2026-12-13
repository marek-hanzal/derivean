#include "SimulationTestSupport.hpp"
#include "planet-probe/fn/DescribeMagma.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

namespace derivean::simulation::test {
namespace {

constexpr world::Vector3Double east{0., 0., -1.};
constexpr world::Vector3Double primeMeridian{1., 0., 0.};
constexpr std::uint32_t column = 5;
constexpr world::QuantityCount mass = world::UnsignedCount{1} << 80u;
constexpr world::QuantityCount energy = world::UnsignedCount{1} << 82u;

nlohmann::json probeMagma(const planet::PlanetMaterials& materials, std::uint32_t cell = column) {
    auto volume = nlohmann::json::object();
    if (!planet::appendMagma(volume, materials, cell)) {
        throw std::runtime_error("Magma probe rejected a valid column");
    }
    return volume.at("magma");
}

// These powers of two project to 2^30 kg and 2^50 J. At this scale the added tails disappear in binary64.
void checkAmount(int& failures, const nlohmann::json& amount, int massUnits, int massTail, int energyUnits,
                 int energyTail, const char* description) {
    const nlohmann::json expected{{"massCounts", world::encodeCount(massUnits * mass + massTail)},
                                  {"energyCounts", world::encodeCount(energyUnits * energy + energyTail)},
                                  {"massKilograms", massUnits * 0x1p30 + massTail * 0x1p-50},
                                  {"energyJoules", energyUnits * 0x1p50 + energyTail * 0x1p-32}};
    const auto details = std::string(description) + " | expected " + expected.dump() + ", actual " + amount.dump();
    requireSimulationCondition(failures, amount == expected, details.c_str());
}

void checkAccounts(int& failures, const nlohmann::json& reading) {
    const auto& local = reading.at("byCell");
    const auto& whole = reading.at("planet");
    requireSimulationCondition(failures,
                               reading.at("cellIndex") == column && local.size() == 4 && whole.size() == 4 &&
                                   reading.at("massFractionBits") == 50 && reading.at("energyFractionBits") == 32 &&
                                   reading.at("sourceSilicateLayer") == 2 && reading.at("hostSilicateLayer") == 3 &&
                                   reading.at("extractionIncludedInRadialTransfer") &&
                                   reading.at("heldIncludedInHostStock"),
                               "One column and one planet share the exact units and the same radial face");
    checkAmount(failures, local.at("extracted"), 12, 11, 24, 29, "Gross local extraction");
    checkAmount(failures, local.at("delivered"), 8, 9, 14, 19, "Gross local arrival includes cooled liquid");
    checkAmount(failures, local.at("emplaced"), 4, 2, 10, 10, "Local intrusion and heat");
    checkAmount(failures, local.at("held"), 3, 1, 5, 3, "Local outlet stock");
    checkAmount(failures, whole.at("extracted"), 19, 24, 40, 44, "Planet extraction includes remote column once");
    checkAmount(failures, whole.at("delivered"), 14, 16, 25, 22, "Planet delivery includes cooled arrivals");
    checkAmount(failures, whole.at("emplaced"), 5, 8, 15, 22, "Planet intrusion and heat");
    checkAmount(failures, whole.at("held"), 5, 6, 9, 4, "Planet liquid includes remote outlet once");

    const auto& source = reading.at("opening").at("byCell");
    const auto& globe = reading.at("opening").at("planet");
    checkAmount(failures, source.at("extracted"), 9, 9, 15, 21, "Opening local extraction");
    checkAmount(failures, source.at("delivered"), 6, 8, 10, 16, "Opening local delivery");
    checkAmount(failures, source.at("emplaced"), 3, 1, 5, 5, "Opening local intrusion and heat");
    checkAmount(failures, source.at("held"), 1, 0, 2, 0, "Opening local liquid before cooling");
    checkAmount(failures, globe.at("extracted"), 16, 22, 31, 36, "Opening planetary extraction");
    checkAmount(failures, globe.at("delivered"), 12, 15, 21, 19, "Opening planetary delivery");
    checkAmount(failures, globe.at("emplaced"), 4, 7, 10, 17, "Opening planetary intrusion and heat");
    checkAmount(failures, globe.at("held"), 3, 5, 6, 1, "Opening planetary liquid includes the remote batch");

    const auto& outlets = reading.at("outlets");
    const auto& first = outlets.at(0);
    requireSimulationCondition(
        failures,
        outlets.size() == 3 && first.at("markerIndex") == 4 && outlets.at(1).at("markerIndex") == 4 &&
            outlets.at(2).at("markerIndex") == 5 && first.at("cellIndex") == column &&
            first.at("heightMeters") == -2. && first.at("depthMeters") == 2. && first.at("widthMeters") == .5 &&
            first.at("directionUnit") == nlohmann::json{.6, 0., -.8} && outlets.at(1).at("longitudeDegrees") == 90.,
        "Preserve two batches from marker 4 in arrival order with their own positions");
    checkAmount(failures, first.at("liquid"), 1, 0, 1, 0, "Cooled first batch differs from the opening stock");
}

void checkPaths(int& failures, const nlohmann::json& reading) {
    const auto& paths = reading.at("paths");
    requireSimulationCondition(
        failures,
        reading.at("start") == nlohmann::json{{"epochSeconds", 1.e17}, {"localSeconds", .125}} &&
            reading.at("durationSeconds") == 1200. && paths.size() == 4 && paths.at(0).at("markerIndex") == 0 &&
            paths.at(0).at("state") == "noTransfer" && paths.at(0).at("mouthWidthMeters") == 3. &&
            paths.at(0).at("feederWidthMeters") == 0. && paths.at(1).at("markerIndex") == 2 &&
            paths.at(1).at("state") == "emplaced" && paths.at(2).at("markerIndex") == 4 &&
            paths.at(2).at("state") == "delivered" && paths.at(3).at("markerIndex") == 5 &&
            paths.at(3).at("state") == "partiallyDelivered",
        "Only local paths in marker order, including a wide mouth without flow and one count short of full delivery");
    const auto& stopped = paths.at(1);
    requireSimulationCondition(
        failures,
        stopped.at("cellIndex") == column && stopped.at("directionUnit") == nlohmann::json{0., 0., -1.} &&
            stopped.at("latitudeDegrees") == 0. && stopped.at("longitudeDegrees") == 90. &&
            stopped.at("sourceHeightMeters") == -1000. && stopped.at("sourceDepthMeters") == 1000. &&
            stopped.at("outletHeightMeters") == 10. && stopped.at("outletDepthMeters") == -10. &&
            stopped.at("riseMeters") == 125. && stopped.at("endHeightMeters") == -875. &&
            stopped.at("endDepthMeters") == 875. && stopped.at("travelSeconds") == 62.5 &&
            stopped.at("velocityMetersPerSecond") == 2. && stopped.at("pressureHeadPascals") == 10000. &&
            stopped.at("sourceTemperatureKelvin") == 1800. && stopped.at("hostTemperatureKelvin") == 850. &&
            stopped.at("feederWidthMeters") == .25 && stopped.at("availableMeltKilograms") == 0x1p34 &&
            stopped.at("upwellingKilograms") == 0x1p33,
        "An intrusion rises 125 m on its own radial direction from 1000 m depth over 62.5 s");
    const auto& transfer = paths.at(2).at("transfer");
    checkAmount(failures, transfer.at("extracted"), 1, 1, 4, 7, "Last interval extraction on marker 4");
    checkAmount(failures, transfer.at("delivered"), 1, 1, 2, 3, "Last interval delivery on marker 4");
    checkAmount(failures, transfer.at("emplaced"), 0, 0, 2, 4, "Heat left despite full mass delivery");
    checkAmount(failures, paths.at(3).at("transfer").at("emplaced"), 0, 1, 1, 1, "One mass count survives subtraction");
}

void checkRejections(int& failures, world::MaterialInventory& inventory, planet::MantleFlow& flow,
                     const planet::PlanetMaterials& materials) {
    const auto rejected = [&] {
        nlohmann::json volume{{"depthMeters", 1.}};
        return !planet::appendMagma(volume, materials, column) && volume == nlohmann::json{{"depthMeters", 1.}};
    };
    constexpr auto maximum = std::numeric_limits<world::QuantityCount>::max();
    auto& magma = inventory.magma;
    const auto remote = magma.byCell.front();
    magma.byCell.front().extracted.mass = maximum;
    requireSimulationCondition(failures, rejected(), "Planet mass overflow leaves no partial JSON");
    magma.byCell.front() = remote;
    magma.byCell.front().extracted.internalEnergy = maximum;
    requireSimulationCondition(failures, rejected(), "Planet energy overflow leaves no partial JSON");
    magma.byCell.front() = remote;
    magma.outlets.front().liquid.internalEnergy = maximum;
    requireSimulationCondition(failures, rejected(), "Overflow in active outlet stock rejects the reading");
    magma.outlets.front().liquid.internalEnergy = energy;
    magma.outlets.front().cellIndex = inventory.grid->totalCellCount;
    requireSimulationCondition(failures, rejected(), "An unknown outlet cell cannot be counted as a remote batch");
    magma.outlets.front().cellIndex = column;
    auto& path = flow.magmaPaths.back();
    path.transfer.delivered.internalEnergy = std::numeric_limits<world::QuantityCount>::min();
    requireSimulationCondition(failures, rejected(), "Overflow subtracting delivered path energy is detected");
    path.transfer = {};
    path.travelSeconds = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, rejected(), "Invalid duration cannot silently serialize as a null");
    path.travelSeconds = 0.;
    path.direction = {};
    requireSimulationCondition(failures, rejected(), "A missing direction has no position");
    path.direction = east;
    path.markerIndex = 4;
    requireSimulationCondition(failures, rejected(), "Two paths from one marker would duplicate its transfer");
    path.markerIndex = 5;
    flow.start.localSeconds = std::numeric_limits<double>::infinity();
    requireSimulationCondition(failures, rejected(), "An invalid split clock cannot date the paths");
    flow.start.localSeconds = .125;
    flow.openingMagma.byCell.emplace_back();
    requireSimulationCondition(failures, rejected(), "An extra opening account leaves no partial JSON");
    flow.openingMagma.byCell.pop_back();
    magma.byCell.pop_back();
    requireSimulationCondition(failures, rejected(), "Incomplete cumulative accounts cannot supply a planet total");
}

} // namespace

int runMagmaProbeTests() {
    int failures{};
    auto inventory = std::make_shared<world::MaterialInventory>();
    inventory->grid = world::buildWorldGrid(1, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    planet::PlanetMaterials materials{.inventory = inventory};
    auto initial = nlohmann::json::object();
    requireSimulationCondition(failures, planet::appendMagma(initial, materials, column) && initial.empty(),
                               "No invented observation before the first physical interval");

    auto flow = std::make_shared<planet::MantleFlow>();
    materials.mantleFlow = flow;
    flow->start = {1.e17, .125};
    flow->durationSeconds = 1200.;
    const auto quiet = probeMagma(materials);
    requireSimulationCondition(
        failures,
        quiet.at("intervalClosed") == false && quiet.at("opening").at("byCell") == quiet.at("byCell") &&
            quiet.at("opening").at("planet") == quiet.at("planet") && quiet.at("paths") == nlohmann::json::array() &&
            quiet.at("outlets") == nlohmann::json::array(),
        "An interval without damaged markers publishes empty paths and batches");
    planet::MagmaPath path{.cellIndex = column,
                           .direction = east,
                           .sourceHeightMeters = -1000.,
                           .outletHeightMeters = 10.,
                           .sourceTemperatureKelvin = 1800.,
                           .hostTemperatureKelvin = 850.,
                           .mouthWidthMeters = 3.,
                           .upwellingKilograms = 0x1p33,
                           .availableMeltKilograms = 0x1p34};
    flow->magmaPaths = {path, {.cellIndex = 0, .markerIndex = 1, .direction = primeMeridian}};
    const auto empty = probeMagma(materials);
    requireSimulationCondition(failures,
                               empty.at("byCell") == empty.at("planet") && empty.at("outlets").empty() &&
                                   empty.at("paths").size() == 1 &&
                                   empty.at("paths").front().at("state") == "noTransfer",
                               "An accepted interval can have a trace before the first extraction");
    checkAmount(failures, empty.at("planet").at("extracted"), 0, 0, 0, 0, "No extraction before dense accounts");

    path.markerIndex = 2;
    path.feederWidthMeters = .25;
    path.pressureHeadPascals = 10000.;
    path.velocityMetersPerSecond = 2.;
    path.riseMeters = 125.;
    path.travelSeconds = 62.5;
    path.transfer = {{mass, 2 * energy}, {}};
    flow->magmaPaths.push_back(path);
    path.markerIndex = 4;
    path.riseMeters = 1010.;
    path.travelSeconds = 505.;
    path.transfer = {{mass + 1, 4 * energy + 7}, {mass + 1, 2 * energy + 3}};
    flow->magmaPaths.push_back(path);
    path.markerIndex = 5;
    path.transfer = {{mass + 1, 3 * energy + 1}, {mass, 2 * energy}};
    flow->magmaPaths.push_back(path);

    auto& magma = inventory->magma;
    magma.byCell.resize(inventory->grid->totalCellCount);
    magma.byCell.front() = {{7 * mass + 13, 16 * energy + 15}, {6 * mass + 7, 11 * energy + 3}};
    magma.byCell.at(column) = {{12 * mass + 11, 24 * energy + 29}, {8 * mass + 9, 14 * energy + 19}};
    magma.outlets = {{column, 4, {.6, 0., -.8}, -2., .5, {mass, energy}},
                     {0, 1, primeMeridian, 5., 2., {2 * mass + 5, 4 * energy + 1}},
                     {column, 4, east, 10., 3., {mass + 1, 2 * energy + 3}},
                     {column, 5, east, 10., 3., {mass, 2 * energy}}};
    flow->openingMagma = magma;
    flow->openingMagma.outlets.resize(2);
    flow->openingMagma.outlets.front().liquid.internalEnergy = 2 * energy;
    flow->openingMagma.byCell.at(column) = {{9 * mass + 9, 15 * energy + 21}, {6 * mass + 8, 10 * energy + 16}};

    const auto reading = probeMagma(materials);
    requireSimulationCondition(
        failures, nlohmann::json::parse(reading.dump()) == reading,
        "Serializing and parsing preserves exact counts, both clock words and the reported measurements");
    checkAccounts(failures, reading);
    checkPaths(failures, reading);
    const auto remote = probeMagma(materials, 0);
    requireSimulationCondition(failures,
                               remote.at("planet") == reading.at("planet") && remote.at("paths").size() == 1 &&
                                   remote.at("outlets").size() == 1 && remote.at("paths").at(0).at("markerIndex") == 1,
                               "Changing the probe changes the paths and batches but preserves planetary accounts");
    const auto stored = probeMagma({inventory});
    requireSimulationCondition(failures,
                               stored.at("byCell") == reading.at("byCell") &&
                                   stored.at("outlets") == reading.at("outlets") && !stored.contains("paths") &&
                                   !stored.contains("start") && !stored.contains("intervalClosed") &&
                                   !stored.contains("opening"),
                               "An inventory alone has no interval to describe");
    checkRejections(failures, *inventory, *flow, materials);
    return failures;
}

} // namespace derivean::simulation::test
