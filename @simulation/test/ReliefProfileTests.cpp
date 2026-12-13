// 365 lines. One seam fixture checks both directions, physical attribution, serialization and rejection.
#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet-probe/fn/DescribeVolume.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"

#include <chrono>
#include <filesystem>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

constexpr unsigned panelWidth = 11;
constexpr double radius = planet::planetReferenceRadiusMeters;
constexpr double base = radius * 63. / 64.;
// Up to 32 binary64 roundings in the forward and inverse sector calculations at a scale of 70 m.
constexpr double tolerance = 32. * 70. * std::numeric_limits<double>::epsilon();

world::MaterialInventory smallPlanet() {
    const auto grid = world::buildWorldGrid(panelWidth, planet::referenceRadiiMeters, radius);
    return planet::makeInitialInventory(grid, std::nullopt).value();
}

// Independently integrate (r / R)^2 from each reference boundary. Units are m³ per m².
double sweptDepth(double boundary, double shift) {
    return shift * (boundary * boundary + boundary * shift + shift * shift / 3.) / (radius * radius);
}

world::QuantityCount counts(double kilograms) {
    world::QuantityCount result{};
    if (!world::quantizeMass(kilograms, result)) {
        throw std::runtime_error("Relief fixture exceeds the count range");
    }
    return result;
}

void checkProbe(int& failures, const planet::PlanetMaterials& materials, std::uint32_t cell, unsigned side,
                world::QuantityCount surfaceGain, world::QuantityCount basalGain, world::QuantityCount magma = 0) {
    const auto direction = materials.inventory->grid->cellDirections.at(cell);
    const auto upper = planet::describeVolume(materials, direction, 750.);
    const auto lower = planet::describeVolume(materials, direction, 120000.);
    const auto cut = planet::describeVolume(materials, direction, 750., 1, 1);
    const auto& relief = upper.at("relief");
    const auto& change = relief.at("change");
    requireSimulationCondition(
        failures,
        relief == lower.at("relief") && relief == cut.at("relief") && !cut.contains("mantleFlow") &&
            relief.at("surfaceHeightMeters") == upper.at("surfaceHeightMeters") &&
            relief.at("basalDisplacementMeters") == materials.inventory->basalDisplacementsMeters.at(cell),
        "Both stocks and a private cut share the column profile without invented rates on the cut");
    const auto& top = upper.at("mantleFlow");
    const auto& bottom = lower.at("mantleFlow");
    requireSimulationCondition(failures,
                               change.at("openingDynamicSupportMeters") == -2.75 &&
                                   change.at("openingUpperSupportMeters") ==
                                       materials.mantleFlow->openingUpperSupportMeters.at(cell),
                               "The probe preserves the distinct total and upper supports for the selected column");
    requireSimulationCondition(
        failures,
        change.at("sheetMassGainCounts") == world::encodeCount(surfaceGain / 3) &&
            change.at("upperAdjustmentMassGainCounts") == world::encodeCount(surfaceGain - surfaceGain / 3) &&
            change.at("compensationMassGainCounts") == world::encodeCount(basalGain + surfaceGain / 3) &&
            top.at("outwardSheetMassCounts").at(side) == world::encodeCount(-surfaceGain / 3) &&
            bottom.at("outwardSheetMassCounts").at(side) == world::encodeCount(0) &&
            change.at("magmaMassGainCounts") == world::encodeCount(magma) &&
            change.at("magmaMassGainKilograms") == world::massKilograms({.mass = magma}) &&
            (magma ? change.at("magmaHeightGainMeters") > 0. : change.at("magmaHeightGainMeters") == 0.) &&
            change.at("surfaceMassGainCounts") == world::encodeCount(surfaceGain + magma) &&
            change.at("basalMassGainCounts") == world::encodeCount(basalGain - magma) &&
            change.at("massFractionBits") == world::massFractionBits &&
            top.at("massGainCounts") == change.at("surfaceMassGainCounts") &&
            bottom.at("massGainCounts") == change.at("basalMassGainCounts") &&
            bottom.at("openingBasalDisplacementMeters") == change.at("openingBasalDisplacementMeters") &&
            top.at("openingHeightMeters") == change.at("openingSurfaceHeightMeters"),
        "Both gains agree with the six net faces while sheet and pressure isolate the lateral transfers");
    requireSimulationCondition(failures,
                               top.at("outwardSurfaceMassCounts").at(side) == world::encodeCount(-surfaceGain) &&
                                   bottom.at("outwardBasalMassCounts").at(side) == world::encodeCount(-basalGain) &&
                                   top.at("outwardBasalMassCounts").at(side) == world::encodeCount(0) &&
                                   bottom.at("outwardSurfaceMassCounts").at(side) == world::encodeCount(0),
                               "Each adjustment appears only on its own layer and points out of the selected cell");
}

void checkMagmaExchange(int& failures, const planet::PlanetMaterials& materials, planet::MantleFlow& flow,
                        const planet::MantleEdge& edge, const planet::ReliefChange& lateral) {
    const auto cell = edge.first;
    const auto& grid = *materials.inventory->grid;
    const auto direction = grid.cellDirections.at(cell);
    auto& radial = flow.transfers.at(flow.transfers.size() - grid.totalCellCount + cell).mass;
    flow.magmaPaths = {{.cellIndex = cell, .markerIndex = 0, .direction = direction},
                       {.cellIndex = cell, .markerIndex = 1, .direction = direction}};
    const auto change = [&] {
        return planet::reliefProfile(materials, cell).value().change.value();
    };
    const auto blocked = change();
    requireSimulationCondition(failures,
                               blocked.magmaMassGainCounts == 0 && blocked.magmaHeightGainMeters == 0. &&
                                   blocked.surfaceMassGainCounts == lateral.surfaceMassGainCounts &&
                                   blocked.basalMassGainCounts == lateral.basalMassGainCounts,
                               "Two blocked paths leave the original lateral gains unchanged");

    flow.magmaPaths[1].transfer = {.extracted = {.mass = 1}, .delivered = {.mass = 1}};
    ++radial;
    const auto single = change();
    requireSimulationCondition(failures,
                               single.magmaMassGainCounts == 1 && single.magmaHeightGainMeters > 0. &&
                                   single.surfaceMassGainCounts == lateral.surfaceMassGainCounts + 1 &&
                                   single.basalMassGainCounts == lateral.basalMassGainCounts - 1,
                               "One count of ascending magma survives a net downward face of 16 counts");

    // The first marker stalls in the upper stock. Only the single count reaches the lip.
    constexpr double kilograms = 0x1p52;
    const auto intrusion = counts(kilograms);
    flow.magmaPaths[0].transfer.extracted.mass = intrusion;
    radial += intrusion;
    const auto mixed = change();
    checkProbe(failures, materials, cell, edge.firstSide, lateral.surfaceMassGainCounts, lateral.basalMassGainCounts,
               intrusion + 1);
    checkProbe(failures, materials, edge.second, edge.secondSide, -lateral.surfaceMassGainCounts,
               -lateral.basalMassGainCounts);
    requireSimulationCondition(failures,
                               mixed.sheetHeightGainMeters == lateral.sheetHeightGainMeters &&
                                   mixed.upperAdjustmentHeightGainMeters == lateral.upperAdjustmentHeightGainMeters &&
                                   mixed.compensationHeightGainMeters == lateral.compensationHeightGainMeters,
                               "Magma leaves each lateral height contribution unchanged");
    const auto& network = *materials.network;
    const double area = grid.cellAreasSquareMeters.at(cell);
    const double upper = kilograms / network.densityKilogramsPerCubicMeter / area;
    const double lower = kilograms / network.basalDensityKilogramsPerCubicMeter / area;
    const double before = materials.inventory->surfaceDisplacementsMeters.at(cell);
    // Allow rounding in both separate volume projections and the inverse sector at the larger input scale.
    requireSimulationNear(failures, "Magma moves equal mass between stocks at their respective densities",
                          sweptDepth(radius + before, mixed.magmaHeightGainMeters), upper - lower,
                          32. * upper * std::numeric_limits<double>::epsilon(), "m");
    requireSimulationNear(failures, "Two stock changes and four processes",
                          mixed.surfaceHeightGainMeters + mixed.basalHeightGainMeters,
                          mixed.sheetHeightGainMeters + mixed.upperAdjustmentHeightGainMeters +
                              mixed.compensationHeightGainMeters + mixed.magmaHeightGainMeters,
                          tolerance, "m");
    auto& incoming = flow.transfers.at(flow.transfers.size() - 2 * grid.totalCellCount + cell).mass;
    ++incoming;
    requireSimulationCondition(failures, !planet::reliefProfile(materials, cell),
                               "Reject a lower stock imbalance of one count even when the upper gain agrees");
    --incoming;
    --radial;
    requireSimulationCondition(failures, !planet::reliefProfile(materials, cell),
                               "Reject one missing radial count even when the column total is conserved");
    radial -= intrusion;
    flow.magmaPaths.clear();
}

} // namespace

int runReliefProfileTests() {
    int failures{};
    auto inventory = std::make_shared<world::MaterialInventory>(smallPlanet());
    const auto& grid = *inventory->grid;
    const auto network = planet::buildMantleNetwork(grid, planet::deriveHydrostaticProfile(*inventory).value());
    const auto width = grid.totalCellCount;
    const auto cell = world::surfaceIndex(panelWidth, 0, panelWidth - 1, panelWidth / 2);
    planet::PlanetMaterials materials{.inventory = inventory, .network = network};
    const auto initial = planet::reliefProfile(materials, cell).value();
    const auto volume = planet::describeVolume(materials, grid.cellDirections.at(cell), 750.);
    requireSimulationCondition(failures,
                               initial.thicknessMeters == radius - base && initial.surfaceHeightMeters == 0. &&
                                   initial.basalDisplacementMeters == 0. &&
                                   initial.compensationRadiusMeters == radius * 15. / 16. &&
                                   initial.pressureAnomalyPascals == 0. && !initial.change &&
                                   !volume.at("relief").contains("change") && !volume.contains("mantleFlow"),
                               "At assembly the complete upper stock is present without motion");
    requireSimulationCondition(
        failures,
        !planet::reliefProfile({}, 0) && !planet::reliefProfile({inventory}, cell) &&
            !planet::reliefProfile(materials, width) &&
            !planet::describeVolume({inventory}, grid.cellDirections.at(cell), 750.).contains("relief"),
        "No relief outside the grid or without the inventory and physical reference");

    const auto index = network->edgeBySide.at(cell)[1];
    const auto& edge = network->edges.at(index);
    const auto edges = network->edges.size();
    auto flow = std::make_shared<planet::MantleFlow>();
    flow->durationSeconds = 12.5;
    flow->responses = std::make_shared<std::vector<planet::MantleResponse>>(4 * width);
    flow->motions = std::make_shared<std::vector<planet::MantleMotion>>(4 * width);
    flow->outwardHeatCounts.resize(4 * width);
    flow->transfers.resize(network->faces.size());
    flow->sheetTransfers.resize(edges);
    flow->openingDynamicSupportMeters.resize(width, -2.75);
    flow->openingUpperSupportMeters.resize(width);
    flow->openingUpperSupportMeters[edge.first] = 1.25;
    flow->openingUpperSupportMeters[edge.second] = -0.5;
    flow->surfaceTransfers.resize(edges);
    flow->basalTransfers.resize(edges);
    flow->openingHeightsMeters.resize(width);
    flow->openingBasalDisplacementsMeters.resize(width);
    inventory->surfaceDisplacementsMeters.resize(width);
    inventory->basalDisplacementsMeters.resize(width);
    materials.mantleFlow = flow;

    // Exchange the two elevations across a seam, growing a root at the first cell.
    constexpr double opening = 25.75, closing = 30.25, openingBase = -32.25, closingBase = -36.5;
    flow->openingHeightsMeters[edge.first] = inventory->surfaceDisplacementsMeters[edge.second] = opening;
    flow->openingHeightsMeters[edge.second] = inventory->surfaceDisplacementsMeters[edge.first] = closing;
    flow->openingBasalDisplacementsMeters[edge.first] = inventory->basalDisplacementsMeters[edge.second] = openingBase;
    flow->openingBasalDisplacementsMeters[edge.second] = inventory->basalDisplacementsMeters[edge.first] = closingBase;
    const double area = grid.cellAreasSquareMeters.at(cell);
    const double basalDepth = sweptDepth(base, closingBase) - sweptDepth(base, openingBase);
    const double surfaceDepth = sweptDepth(radius, closing) - sweptDepth(radius, opening) - basalDepth;
    // Keep distinct low bits below the spacing of the floating point projections.
    const auto surfaceGain = counts(surfaceDepth * area * network->densityKilogramsPerCubicMeter) + 3;
    const auto basalGain = counts(basalDepth * area * network->basalDensityKilogramsPerCubicMeter) - 5;
    flow->sheetTransfers[index] = -surfaceGain / 3;
    flow->surfaceTransfers[index] = -surfaceGain;
    flow->basalTransfers[index] = -basalGain;
    constexpr world::QuantityCount loop = -17;
    flow->transfers[3 * edges + index].mass = -surfaceGain + loop;
    flow->transfers[2 * edges + index].mass = -basalGain - loop;
    flow->transfers[4 * edges + 2 * width + edge.first].mass = loop;
    flow->transfers[4 * edges + 2 * width + edge.second].mass = -loop;
    checkProbe(failures, materials, edge.first, edge.firstSide, surfaceGain, basalGain);
    checkProbe(failures, materials, edge.second, edge.secondSide, -surfaceGain, -basalGain);

    const auto profile = planet::reliefProfile(materials, cell).value();
    const auto& change = profile.change.value();
    requireSimulationCondition(failures,
                               profile.thicknessMeters == radius - base + closing - closingBase &&
                                   change.durationSeconds == 12.5 && change.surfaceMassGainCounts == surfaceGain &&
                                   change.basalMassGainCounts == basalGain && change.surfaceMassGainKilograms > 0. &&
                                   change.basalMassGainKilograms < 0.,
                               "A gain of upper material and loss of underlying material thicken the upper stock");
    requireSimulationNear(failures, "Surface-only change at opening base -32.25 m",
                          sweptDepth(radius, opening + change.surfaceHeightGainMeters) - sweptDepth(radius, opening),
                          surfaceDepth, tolerance, "m");
    requireSimulationNear(failures, "Changes in both stocks",
                          change.surfaceHeightGainMeters + change.basalHeightGainMeters, closing - opening, tolerance,
                          "m");
    requireSimulationNear(failures, "Sheet and the two normal flows",
                          change.sheetHeightGainMeters + change.upperAdjustmentHeightGainMeters +
                              change.compensationHeightGainMeters,
                          closing - opening, tolerance, "m");
    requireSimulationNear(failures, "Closing stock at the reference base",
                          sweptDepth(radius, profile.uncompensatedHeightMeters),
                          sweptDepth(radius, closing) - sweptDepth(base, closingBase), tolerance, "m");
    const auto pressure = [&](double height, double displacement) {
        const double lowerHead = network->basalGravityMetersPerSecondSquared * displacement;
        const double upperHead = network->gravityMetersPerSecondSquared * height - lowerHead;
        return network->densityKilogramsPerCubicMeter * upperHead +
               network->basalDensityKilogramsPerCubicMeter * lowerHead;
    };
    // Two rounded pressure terms below 2 MPa, including their subtraction.
    requireSimulationNear(failures, "Pressure before the interval", change.openingPressureAnomalyPascals,
                          pressure(opening, openingBase), 2.e-9, "Pa");
    requireSimulationNear(failures, "Pressure at the confirmed interfaces", profile.pressureAnomalyPascals,
                          pressure(closing, closingBase), 2.e-9, "Pa");

    checkMagmaExchange(failures, materials, *flow, edge, change);

    // A connected sheet moves a positive upper mass and displaces exactly its mass below.
    flow->sheetTransfers[index] = -surfaceGain;
    flow->basalTransfers[index] = surfaceGain;
    const auto onlySheet = planet::reliefProfile(materials, cell).value().change.value();
    requireSimulationCondition(failures, onlySheet.compensationHeightGainMeters == 0.,
                               "Sheet return without basal pressure relief");
    requireSimulationCondition(failures,
                               onlySheet.compensationMassGainCounts == 0 &&
                                   onlySheet.upperAdjustmentMassGainCounts == 0 &&
                                   onlySheet.upperAdjustmentHeightGainMeters == 0.,
                               "No independent normal transport on either layer in pure sheet transfer");
    requireSimulationNear(
        failures, "Connected exchange displaces the volume difference",
        sweptDepth(radius, opening + onlySheet.sheetHeightGainMeters) - sweptDepth(radius, opening),
        surfaceDepth * (1. - network->densityKilogramsPerCubicMeter / network->basalDensityKilogramsPerCubicMeter),
        tolerance, "m");
    flow->basalTransfers[index] = surfaceGain / 2;
    const auto opposing = planet::reliefProfile(materials, cell).value().change.value();
    requireSimulationCondition(failures,
                               opposing.compensationHeightGainMeters > 0. && opposing.basalHeightGainMeters < 0.,
                               "Basal relaxation raises the surface even as sheet return lowers the base");

    // Two individually large transfers leave a single count, too small to change a rounded elevation.
    const auto other = network->edgeBySide.at(cell)[0];
    const auto large = counts(0x1p40);
    flow->surfaceTransfers[other] = network->edges.at(other).first == cell ? large : -large;
    flow->surfaceTransfers[index] = -large - 1;
    flow->basalTransfers[index] = 1;
    inventory->surfaceDisplacementsMeters[cell] = opening;
    inventory->basalDisplacementsMeters[cell] = openingBase;
    const auto tiny = planet::reliefProfile(materials, cell).value().change.value();
    requireSimulationCondition(failures,
                               tiny.surfaceMassGainCounts == 1 && tiny.basalMassGainCounts == -1 &&
                                   tiny.surfaceHeightGainMeters > 0. && tiny.basalHeightGainMeters < 0.,
                               "Opposing transfers retain both signs after cancellation to one mass count");

    flow->openingUpperSupportMeters[cell] = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, !planet::reliefProfile(materials, cell),
                               "Reject nonfinite upper support even with valid total support");
    flow->openingUpperSupportMeters[cell] = 1.25;
    flow->openingUpperSupportMeters.pop_back();
    const auto incomplete = planet::describeVolume(materials, grid.cellDirections.at(cell), 750.);
    requireSimulationCondition(failures, !incomplete.contains("relief") && incomplete.at("mantleFlow").is_null(),
                               "A truncated upper support field invalidates both interval readings");
    flow->openingUpperSupportMeters.resize(width);

    flow->basalTransfers[index] = std::numeric_limits<world::QuantityCount>::min();
    requireSimulationCondition(failures, !planet::reliefProfile(materials, edge.second),
                               "Reject an unrepresentable outward transfer");
    flow->basalTransfers.pop_back();
    requireSimulationCondition(
        failures,
        !planet::reliefProfile(materials, cell) &&
            !planet::describeVolume(materials, grid.cellDirections.at(cell), 750.).contains("relief"),
        "A short transfer array cannot provide a confirmed change");
    materials.mantleFlow.reset();
    inventory->surfaceDisplacementsMeters[cell] = 30000.;
    inventory->basalDisplacementsMeters[cell] = -30000.;
    requireSimulationCondition(failures, !planet::reliefProfile(materials, cell),
                               "Reject displacements outside the resolved thickness range");
    inventory->basalDisplacementsMeters[cell] = -radius;
    requireSimulationCondition(failures, !planet::reliefProfile(materials, cell),
                               "Reject a base below the compensation radius");
    inventory->basalDisplacementsMeters.pop_back();
    requireSimulationCondition(failures, !planet::reliefProfile(materials, cell),
                               "Reject a truncated basal displacement field");
    return failures;
}

int runReliefArchiveTests() {
    int failures{};
    auto directory = std::filesystem::current_path();
    if (directory.filename() == "@simulation") {
        directory = directory.parent_path();
    }
    directory /= ".out/simulation";
    std::filesystem::create_directories(directory);
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto path = directory / ("relief-" + std::to_string(stamp) + ".world");
    {
        auto inventory = smallPlanet();
        const auto network =
            planet::buildMantleNetwork(*inventory.grid, planet::deriveHydrostaticProfile(inventory).value());
        const auto width = inventory.grid->totalCellCount;
        inventory.surfaceDisplacementsMeters.resize(width, 1.e-12);
        inventory.basalDisplacementsMeters.resize(width, -1.e-12);
        const auto stored = world::saveInventory(path, inventory, {}, 1);
        const planet::PlanetMaterials materials{.inventory = stored, .network = network};
        bool valid = true;
        for (std::uint32_t cell = 0; cell < width; ++cell) {
            const auto profile = planet::reliefProfile(materials, cell);
            valid = valid && profile && !profile->change && profile->uncompensatedHeightMeters > 1.e-12;
        }
        const auto residency = world::blockResidency(*stored);
        requireSimulationCondition(
            failures, valid && residency.stored && !residency.reads && !residency.cached,
            "The whole map retains shifts smaller than the radius spacing without fetching any cold blocks");
    }
    std::filesystem::remove(path);
    return failures;
}

} // namespace derivean::simulation::test
