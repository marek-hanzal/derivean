#include "SimulationTestSupport.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-archive/fn/MagmaFields.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-magma/fn/ValidateMagma.hpp"

#include <array>
#include <limits>
#include <stdexcept>
#include <utility>

namespace derivean::simulation::test {
namespace {

using namespace world;
constexpr QuantityCount mass = (UnsignedCount{1} << 114u) + 17;
constexpr QuantityCount energy = (UnsignedCount{1} << 119u) + 11;
constexpr QuantityCount maximum = std::numeric_limits<QuantityCount>::max();

MagmaInventory deliveries(const WorldGrid& grid) {
    MagmaInventory magma;
    magma.byCell.resize(grid.totalCellCount);
    magma.byCell[1] = {{40, 90}, {20, 45}};
    magma.byCell[2] = {{mass + 100, energy + 200}, {mass + 90, energy + 180}};
    magma.outlets.push_back({1, 0, grid.cellDirections[1], 0., 1., {20, 45}});
    magma.lava.push_back({.pulses = (std::uint64_t{1} << 48u) + 1,
                          .delivered = {mass, energy},
                          .emittedEnergy = energy - 8,
                          .conductedEnergy = 7,
                          .floorMass = 4,
                          .roofMass = 5,
                          .gapVolumeCubicMeters = 1.125,
                          .stationMass = {mass - 10}});
    magma.lava.front().stationMass.back() = 1;
    magma.lava.push_back({.markerIndex = grid.totalCellCount - 1, .pulses = 1, .delivered = {90, 171}});
    magma.lava.back().stationMass[8] = 90;
    magma.assimilated = {0, 9};
    return magma;
}

void checkBalance(int& failures, const WorldGrid& grid) {
    const auto magma = deliveries(grid);
    requireSimulationCondition(
        failures, validMagma(grid, magma),
        "Deposits and a live batch balance after nine energy counts return to the host without mass");
    auto changed = magma;
    const auto reject = [&](const char* description) {
        requireSimulationCondition(failures, !validMagma(grid, changed), description);
        changed = magma;
    };
    changed.lava.front().pulses = std::numeric_limits<std::uint64_t>::max();
    reject("Planetary pulse total cannot exceed the probe counter");
    changed.lava.back().pulses = 91;
    reject("Each pulse carries at least one mass count");
    --changed.byCell[2].delivered.mass;
    reject("A one-count excess of deposited mass cannot round away");
    ++changed.byCell[2].delivered.internalEnergy;
    reject("One energy count cannot disappear from the original deliveries");
    --changed.byCell[1].delivered.mass;
    ++changed.byCell[2].delivered.mass;
    reject("A global balance cannot cover an active overdraft in the source cell");
    changed.assimilated.mass = -1;
    --changed.byCell[2].delivered.mass;
    reject("A negative assimilated mass cannot offset surplus lava");
    changed.assimilated.internalEnergy = -1;
    changed.byCell[2].delivered.internalEnergy -= 10;
    reject("A negative assimilated heat cannot offset surplus energy");
    changed.lava.back().markerIndex = 0;
    reject("A material marker cannot own two deposits");
    std::swap(changed.lava.front(), changed.lava.back());
    reject("Marked deposits must be strictly ordered");
    changed.lava.back().markerIndex = grid.totalCellCount;
    reject("The last marker is one below the cell count");
    changed.outlets.clear();
    reject("Frozen deposits cannot explain a missing active batch");
    changed = {};
    changed.lava = magma.lava;
    reject("Initial inventory cannot contain lava without source accounts");
    changed = {};
    changed.assimilated.mass = 1;
    reject("Initial inventory cannot contain assimilated mass without source accounts");
    changed = {};
    changed.assimilated.internalEnergy = 1;
    reject("Initial inventory cannot contain a heat transfer without source accounts");

    changed = {};
    changed.byCell.resize(grid.totalCellCount);
    changed.byCell.front() = {{2, 4}, {1, 3}};
    requireSimulationCondition(failures, !validMagma(grid, changed),
                               "One mass count and three energy counts cannot disappear after delivery");
    changed.assimilated = {1, 3};
    requireSimulationCondition(failures, validMagma(grid, changed), "A retired marker can return its entire deposit");
    changed.assimilated = {};
    changed.lava.push_back({.pulses = 1, .delivered = {1, 3}, .floorMass = 1});
    requireSimulationCondition(failures, validMagma(grid, changed), "A filled floor with no gap can own all the mass");
    changed.lava.push_back({.markerIndex = 1, .pulses = 1});
    requireSimulationCondition(failures, !validMagma(grid, changed), "A sparse archive cannot hold an empty deposit");
}

void checkDeposit(int& failures, const WorldGrid& grid) {
    auto magma = deliveries(grid);
    auto& deposit = magma.lava.front();
    const auto original = deposit;
    const auto reject = [&](const char* description) {
        requireSimulationCondition(failures, !validMagma(grid, magma), description);
        deposit = original;
    };
    deposit.pulses = 0;
    reject("Deposited rock needs a pulse");
    ++deposit.floorMass;
    reject("One extra floor count exceeds the delivery");
    --deposit.stationMass.back();
    reject("The last station must be included in the balance");
    deposit.stationMass[7] = -1;
    ++deposit.stationMass[8];
    reject("Negative station mass cannot cancel an adjacent positive mass");
    deposit.floorMass = -1;
    deposit.stationMass[0] += 5;
    reject("Negative floor mass cannot offset deposited mass");
    deposit.roofMass = -1;
    deposit.stationMass[0] += 6;
    deposit.gapVolumeCubicMeters = 0.;
    reject("Negative roof mass cannot offset deposited mass");
    deposit.floorMass = 0;
    deposit.stationMass[0] += 4;
    reject("A roof cannot survive without a floor");
    deposit.roofMass = 0;
    deposit.floorMass += 5;
    reject("A gap cannot survive without a roof");
    deposit.gapVolumeCubicMeters = 0.;
    reject("A roof requires positive gap volume");
    deposit.gapVolumeCubicMeters = std::numeric_limits<double>::quiet_NaN();
    reject("Reject a nonfinite gap volume");
    deposit.gapVolumeCubicMeters = std::numeric_limits<double>::infinity();
    reject("Reject an infinite gap volume");
    magma.lava.back().gapVolumeCubicMeters = -1.;
    requireSimulationCondition(failures, !validMagma(grid, magma),
                               "A deposit without a roof cannot have negative space");
    magma.lava.back().gapVolumeCubicMeters = 0.;
    deposit.emittedEnergy = -1;
    reject("Reject negative radiative losses");
    deposit.conductedEnergy = -1;
    reject("Reject negative conductive losses");
    ++deposit.conductedEnergy;
    reject("The two losses together must leave at least one internal energy count");
    deposit.emittedEnergy = maximum;
    deposit.conductedEnergy = maximum;
    reject("Two large losses cannot wrap to leave positive energy");
    deposit.stationMass[1] = maximum;
    deposit.stationMass[2] = maximum;
    deposit.stationMass[3] = 2;
    reject("Station totals cannot wrap by exactly two to the power 128");
    deposit.delivered.internalEnergy = maximum;
    reject("A second deposit cannot overflow the energy total");
    deposit.delivered.mass = maximum;
    deposit.stationMass[0] = maximum - 10;
    reject("A second deposit cannot overflow the mass total");
}

void checkArchive(int& failures, const WorldGrid& grid) {
    const auto magma = deliveries(grid);
    archive::Encoder packed;
    archive::magmaFields(packed, magma);
    MagmaInventory restored;
    const auto unpack = [&] {
        archive::Decoder decoder{packed.bytes};
        archive::magmaFields(decoder, restored);
        decoder.finish();
    };
    unpack();
    requireSimulationCondition(failures, restored == magma && validMagma(grid, restored),
                               "Every bit of the deposits must survive a cold restart");
    restored.lava.at(0).stationMass.fill(77);
    restored.lava.at(1).stationMass.fill(88);
    unpack();
    requireSimulationCondition(failures, restored == magma, "Previously occupied stations clear on reuse");

    MagmaInventory dense;
    dense.byCell.resize(grid.totalCellCount);
    dense.byCell.front() = {{maximum, maximum}, {maximum, maximum}};
    auto& deposit = dense.lava.emplace_back();
    deposit.pulses = 1;
    deposit.delivered = dense.byCell.front().delivered;
    deposit.conductedEnergy = maximum - 1;
    deposit.stationMass.fill(1);
    deposit.stationMass.front() = maximum - (lavaStations - 1);
    packed.bytes.clear();
    archive::magmaFields(packed, dense);
    unpack();
    requireSimulationCondition(failures, restored == dense && validMagma(grid, restored),
                               "All 73 stations can exactly fill the largest signed count");
    const auto reject = [&](const char* description) {
        bool rejected = false;
        try {
            unpack();
        } catch (const std::runtime_error&) {
            rejected = true;
        }
        requireSimulationCondition(failures, rejected, description);
        packed.bytes.clear();
    };
    packed.bytes.pop_back();
    reject("A truncated assimilation record cannot pass");
    packed(std::size_t{}, std::size_t{}, std::numeric_limits<std::size_t>::max());
    reject("An impossible deposit count cannot allocate records");
    const auto header = [&] {
        packed(std::size_t{1}, mass, energy, mass, energy, std::size_t{}, std::size_t{1});
    };
    header();
    packed(QuantityCount{}, QuantityCount{});
    reject("The declared deposit count must fit the remaining bytes before allocation");
    const auto record = [&](std::uint8_t lastByte) {
        header();
        packed(std::uint32_t{}, std::uint64_t{1}, mass, energy, QuantityCount{}, QuantityCount{}, QuantityCount{},
               QuantityCount{}, 0., std::array<std::uint8_t, 10>{0, 0, 0, 0, 0, 0, 0, 0, 0, lastByte});
    };
    record(2);
    packed(QuantityCount{}, QuantityCount{});
    reject("Station 73 lies outside the mesh even when its mask bit fits in the final byte");
    record(1);
    packed(QuantityCount{}, QuantityCount{}, QuantityCount{});
    reject("An occupied station cannot encode a zero mass");
    record(1);
    packed(mass, QuantityCount{});
    reject("Occupied stations require a complete count before the assimilation record");
    const MagmaInventory initial;
    archive::magmaFields(packed, initial);
    unpack();
    requireSimulationCondition(failures, packed.bytes.size() == 56 && restored == initial && validMagma(grid, restored),
                               "The initial world has no deposits, outlets, assimilation or gross accounts");
}

} // namespace

int runLavaArchiveTests() {
    int failures{};
    const auto grid = world::buildWorldGrid(2, std::array{100., 400., 600., 800., 1000., 1400.}, 1000.);
    if (!grid) {
        throw std::runtime_error("Cannot build the lava checkpoint grid");
    }
    checkBalance(failures, *grid);
    checkDeposit(failures, *grid);
    checkArchive(failures, *grid);
    return failures;
}

} // namespace derivean::simulation::test
