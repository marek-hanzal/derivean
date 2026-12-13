#include "SimulationTestSupport.hpp"
#include "world-balance/fn/Posting.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Partition.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <algorithm>
#include <limits>

namespace derivean::simulation::test {
namespace {

using namespace world;

void checkExteriorProjection(int& failures) {
    // Cell 2681 on the 42-wide grid, projected onto the closed exterior. Reuse its
    // direction on a small grid so the radial round trip is independent of panel width.
    constexpr Vector3Double direction{-0.8564146831507577, 0.5160400692871946, -0.016016784129617465};
    constexpr double radiusMeters = 6'371'000.;
    constexpr double outerMeters = 7'963'750.;
    constexpr double topDepthMeters = radiusMeters - outerMeters;
    const auto grid = buildWorldGrid(3, std::array{radiusMeters, outerMeters}, radiusMeters);
    auto inventory = makeInventory(grid, {}, {}, {}).value();
    const auto top = sampleVolume(*grid, {}, direction, topDepthMeters).value();
    requireSimulationCondition(failures, assignMaterial(inventory, top.address, {}), "Assign empty outer volume");
    const auto position = probeCube(*grid, direction, topDepthMeters).centerMeters;
    const auto state = materialAtPoint(inventory, position).state;
    requireSimulationCondition(failures, state == MaterialState::Empty,
                               "Cell 2681 at depth -1592750 m must retain its empty outer owner");
    if (state != MaterialState::Empty) {
        std::fprintf(stderr, "Expected empty, actual state %d at radial offset %.17g m\n", static_cast<int>(state),
                     computeVectorLength(position) - outerMeters);
    }
    constexpr double separationMeters = 1.0e-6;
    const auto inside = probeCube(*grid, direction, topDepthMeters + separationMeters);
    const auto outside = probeCube(*grid, direction, topDepthMeters - separationMeters);
    requireSimulationCondition(failures,
                               materialAtPoint(inventory, inside.centerMeters).state == MaterialState::Empty &&
                                   materialAtPoint(inventory, outside.centerMeters).state == MaterialState::Unavailable,
                               "One micrometre inside remains empty and one micrometre outside is unavailable");
}

void checkPalette(int& failures, const std::shared_ptr<const WorldGrid>& grid) {
    std::vector<MaterialDefinition> definitions;
    std::vector<MaterialContribution> contributions;
    const VolumeAddress source{0, {0, 0, 1}};
    const VolumeAddress other{1, {0, 0, 1}};
    for (unsigned index = 0; index < 256; ++index) {
        MaterialIdentity identity{"material-" + std::to_string(index), 1};
        definitions.push_back({identity, index % 2 ? "ordered" : "disordered"});
        contributions.push_back({identity, {makeBalance(2., static_cast<double>(index)).value(), 0, 0, source}});
    }
    const MaterialComposition composition{{{"carbon", 1.}}};
    for (int pass = 0; pass < 2; ++pass) {
        auto stock = makeInventory(grid, definitions, {composition}, {"assembly"});
        const auto all = std::span(contributions);
        auto last = source;
        last.root[0] = 1;
        if (!stock || !assignMaterial(*stock, other, all.last(1)) ||
            !assignMaterial(*stock, source, all.first(255), true)) {
            requireSimulationCondition(failures, false, "Create two material palettes");
            return;
        }
        requireSimulationCondition(failures, materialAt(*stock, source).block->codes.index() == 0,
                                   "255 distinct definitions fit in one-byte local codes");
        requireSimulationCondition(failures, assignMaterial(*stock, last, all.last(1)), "Add definition 256");
        const auto firstView = materialAt(*stock, source);
        const auto otherView = materialAt(*stock, other);
        bool preserved = firstView.state == MaterialState::Mixture && firstView.portions.size() == 255 &&
                         firstView.block->codes.index() == 1 && otherView.block->codes.index() == 0 &&
                         definitionAt(otherView, 0).identity == definitionAt(materialAt(*stock, last), 0).identity;
        for (std::size_t index = 0; index < firstView.portions.size(); ++index) {
            preserved &= definitionAt(firstView, index).identity == contributions[index].identity &&
                         internalEnergyJoules(firstView.portions[index].balance) == static_cast<double>(index);
        }
        requireSimulationCondition(failures, preserved, "Local widening preserves both palettes and quantities");
        requireSimulationCondition(failures,
                                   definitionAt(firstView, 0).structure != definitionAt(firstView, 1).structure &&
                                       firstView.portions[0].composition == firstView.portions[1].composition,
                                   "Same elemental recipe can have distinct structures");
        std::ranges::reverse(definitions);
    }
}

void checkIdentity(int& failures, const std::shared_ptr<const WorldGrid>& grid) {
    const MaterialDefinition first{{"rock", 1}, "solid"};
    const MaterialDefinition second{{"rock", 2}, "solid"};
    const MaterialComposition recipe{{{"iron", 1.}}};
    auto inventory = makeInventory(grid, {first, second}, {recipe}, {"assembly"}).value();
    const VolumeAddress source{centerBlock, {0, 0, 0}};
    const VolumeAddress target{centerBlock, {1, 0, 0}};
    MaterialContribution donor{first.identity, {makeBalance(2., 10.).value(), 0, 0, source}};
    const MaterialContribution receiver{second.identity, donor.portion};
    requireSimulationCondition(failures,
                               assignMaterial(inventory, source, std::array{donor}) &&
                                   assignMaterial(inventory, target, std::array{receiver}),
                               "Same elements, two versions");
    donor.portion.identifier = materialAt(inventory, source).portions[0].identifier;
    donor.identity = second.identity;
    requireSimulationCondition(failures,
                               !postBalance(inventory, {{source, 0}, {target, 0}}, {1, 2}, 0) &&
                                   !replaceMaterial(inventory, source, std::array{donor}) &&
                                   definitionAt(materialAt(inventory, source), 0).identity == first.identity &&
                                   materialAt(inventory, source).portions[0].balance == donor.portion.balance,
                               "Matching composition cannot merge or relabel two versions of a material");
}

void checkRanges(int& failures, const std::shared_ptr<const WorldGrid>& grid) {
    const MaterialDefinition definition{{"rock", 1}, "solid"};
    const MaterialComposition recipe{{{"iron", 0.3}, {"oxygen", 0.7}}};
    auto stock = makeInventory(grid, {definition}, {recipe}, {"assembly"});
    if (!stock) {
        requireSimulationCondition(failures, false, "Build initial material snapshot");
        return;
    }
    const VolumeAddress source{centerBlock, {0, 0, 0}};
    const VolumeAddress empty{0, {1, 0, 1}};
    std::array parts{
        MaterialContribution{definition.identity, {makeBalance(2., -10., {1., 0., 0.}).value(), 0, 0, source}},
        MaterialContribution{definition.identity, {makeBalance(3., 25., {-1., 0., 0.}).value(), 0, 0, source}}};
    auto invalid = parts;
    invalid[1].identity.version = 2;
    requireSimulationCondition(failures,
                               !assignMaterial(*stock, source, invalid) &&
                                   materialAt(*stock, source).state == MaterialState::Unavailable,
                               "Unknown version rejects whole assignment without inventing vacuum");
    invalid = parts;
    invalid[1].portion.balance.mass = 0;
    requireSimulationCondition(
        failures,
        !assignMaterial(*stock, source, invalid) &&
            !makeInventory(grid, {definition, definition}, {recipe}, {"assembly"}) &&
            !makeInventory(grid, {definition}, {MaterialComposition{{{"iron", .4}}}}, {"assembly"}),
        "Reject zero stock, duplicate definition and incomplete composition");
    requireSimulationCondition(failures,
                               assignMaterial(*stock, empty, {}) &&
                                   materialAt(*stock, empty).state == MaterialState::Empty &&
                                   !specificInternalEnergyJoulesPerKilogram(materialAt(*stock, empty)),
                               "An empty volume has no specific internal energy");
    const auto last = grid->panelWidth - 1;
    const VolumeAddress corner{centerBlock, {last, last, last}};
    requireSimulationCondition(failures,
                               assignMaterial(*stock, corner, parts) &&
                                   materialAt(*stock, corner).portions.size() == 2 &&
                                   materialAt(*stock, source).state == MaterialState::Unavailable,
                               "Central block stores its far corner independently");
    const auto child = childVolume(source, Division::Depth, 1);
    requireSimulationCondition(failures,
                               assignMaterial(*stock, source, parts) && !assignMaterial(*stock, child, parts) &&
                                   !assignMaterial(*stock, source, parts),
                               "One stock only, including after virtual refinement");
    const auto view = materialAt(*stock, child);
    requireSimulationCondition(failures,
                               view.state == MaterialState::Separate && view.portions.size() == 2 &&
                                   view.owner == source &&
                                   view.portions.data() == materialAt(*stock, source).portions.data() &&
                                   momentumKilogramMetersPerSecond(view.portions[0].balance).coordinateX == 1. &&
                                   momentumKilogramMetersPerSecond(view.portions[1].balance).coordinateX == -1. &&
                                   specificInternalEnergyJoulesPerKilogram(view) == 3.,
                               "Separate budgets and signed energy at the original extent");
}

} // namespace

int runWorldMaterialTests() {
    int failures = 0;
    const auto grid = world::buildWorldGrid(3, std::array{2., 3., 5.}, 3.);
    checkExteriorProjection(failures);
    checkPalette(failures, grid);
    checkRanges(failures, grid);
    checkIdentity(failures, grid);
    return failures;
}

} // namespace derivean::simulation::test
