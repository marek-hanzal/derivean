// Relief checks, about 310 lines: the hand-built scenes and the finished tiles of the test worlds
// are judged by the same cover measures (`looseStand`), so they stay in one file.
#include "LandscapeFixture.hpp"

#include "landscape/fn/Process.hpp"
#include "landscape/fn/Strength.hpp"
#include "measure/constant/Angle.hpp"
#include "measure/fn/Block.hpp"
#include "measure/fn/Plane.hpp"
#include "measure/fn/ReliefStats.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <limits>
#include <utility>
#include <vector>

using namespace derivean::sim;

namespace {

// m a face of this rock holds over a horizontal run; `sound` is its cohesion against the usual.
float holds(Material rock, double run, double sound = 1) {
    const float scale = std::pow(float(sound), 0.75f);
    return stableDrop(strengthOf(rock), std::log2(float(run)), scale, std::log2(scale));
}

double degreesOver(Material rock, double run, double sound = 1) { return std::atan(holds(rock, run, sound) / run) * DegreesPerRadian; }

// m of rock and loose cover in the whole domain, as a column sum.
double groundIn(const Domain& domain) {
    double sum = 0;
    for (size_t i = 0; i < domain.cells(); ++i) sum += double(domain.ground.rock[i]) + domain.ground.sediment[0][i] + domain.ground.sediment[1][i] + domain.ground.sediment[2][i];
    return sum;
}

// The greatest height a bare cell stands above a neighbour, over what a fresh face of its rock holds across that run.
double worstFace(const Domain& domain, double sound) {
    double worst = 0;
    for (int z = Halo; z < Halo + TileCells; ++z)
        for (int x = Halo; x < Halo + TileCells; ++x) {
            const size_t i = domain.index(x, z);
            if (domain.hold[i] != Free || domain.sedimentAt(i) > 1) continue;
            for (int k = 0; k < 8; ++k) {
                const size_t other = domain.index(x + NeighborX[k], z + NeighborZ[k]);
                const double drop = domain.ground.rock[i] - domain.ground.rock[other] - domain.sedimentAt(other);
                worst = std::max(worst, drop / holds(domain.unit[i].traits.dominant, NeighborReach[k] * domain.cell, sound));
            }
        }
    return worst;
}

// A tile sends out no more sediment than it eroded and took in. Loads are carried as floats and
// booked in doubles where they cross the edge, so a tile that passes on nearly all it takes in
// matches only to a float's rounding of that throughput: a leak smaller than 1e-7 of it, its own
// deposition included, does not show here.
bool sendsNoMore(const TileLedger& ledger) { return ledger.sedimentOut <= ledger.eroded + ledger.sedimentIn + 1e-7 * (ledger.eroded + ledger.sedimentIn) + 1; }

// m of ground the water took off the tile's own cells, as a mean over them.
double erodedFrom(const Domain& domain) { return domain.ledger.eroded / (domain.cell * domain.cell * TileCells * TileCells); }

// How loose cover stands over a grid: the most a cell's cover rises above the angle of repose of
// its mix over its lowest neighbour (a needle of debris shows here), the thickest cover, and the
// most cover a cell carries above the highest of its eight neighbours (a column standing free).
struct LooseStand {
    double unsupported{}, thickest{}, column{};
};

// `at(x, z)` gives a cell's rock and its three sediment classes; cells on the outer ring only serve
// as neighbours.
template<typename At>
LooseStand looseStand(int size, double cell, At&& at) {
    LooseStand stand;
    for (int z = 1; z < size - 1; ++z)
        for (int x = 1; x < size - 1; ++x) {
            const auto [rock, sediment] = at(x, z);
            double loose = 0, repose = 0;
            for (int c = 0; c < SedimentClasses; ++c) loose += sediment[c], repose += ReposeTan[c] * sediment[c];
            if (loose <= 0) continue;
            stand.thickest = std::max(stand.thickest, loose);
            repose /= loose;
            double highest = -std::numeric_limits<double>::infinity();
            for (int k = 0; k < 8; ++k) {
                const auto [otherRock, otherSediment] = at(x + NeighborX[k], z + NeighborZ[k]);
                const double other = otherRock + otherSediment[0] + otherSediment[1] + otherSediment[2];
                highest = std::max(highest, other);
                stand.unsupported = std::max(stand.unsupported, std::min(loose, rock + loose - other - repose * NeighborReach[k] * cell));
            }
            stand.column = std::max(stand.column, std::min(loose, rock + loose - highest));
        }
    return stand;
}

LooseStand looseStand(const Domain& domain) {
    return looseStand(TileCells, domain.cell, [&](int x, int z) {
        const size_t i = domain.index(Halo - 1 + x, Halo - 1 + z);
        return std::pair{double(domain.ground.rock[i]), std::array<double, SedimentClasses>{domain.ground.sediment[0][i], domain.ground.sediment[1][i], domain.ground.sediment[2][i]}};
    });
}

LooseStand looseStand(const Tile& tile, double cell) {
    return looseStand(TileCells, cell, [&](int x, int z) {
        const size_t i = size_t(z) * TileCells + size_t(x);
        return std::pair{double(tile.now.rock[i]), std::array<double, SedimentClasses>{tile.now.sediment[0][i], tile.now.sediment[1][i], tile.now.sediment[2][i]}};
    });
}

// m of loose cover a cell may carry above all eight neighbours: one cell's run, 45° to its
// orthogonal neighbours, steeper than any class rests at. How thick cover lies is no test of a
// column: the fill of an overdeepened trough is a hundred metres and more thick (Preusser, Reitner
// and Schlüchter 2010, docs/credits/reference-data.md) with its surface flush with the ground
// around, while a column stands free above it.
static_assert(ReposeTan[0] < 1 && ReposeTan[1] < 1 && ReposeTan[2] < 1, "columnLimit assumes every class rests below 45°");
double columnLimit(double cell) { return cell; }

// m a cell's rock stands above the higher rock of the two cells across it, beyond what the model's
// fin rule lets stand there (`FinSlender` times the run, `toppleFins` in Stability.cpp), at worst
// over the tile; 0 or less where no fin stands beyond it. In float, as the model computes it.
double finExcess(const Tile& tile, double cell) {
    double worst = -1e30;
    const std::vector<float>& rock = tile.now.rock;
    for (int z = 1; z < TileCells - 1; ++z)
        for (int x = 1; x < TileCells - 1; ++x) {
            const size_t i = size_t(z) * TileCells + size_t(x);
            for (int k = 0; k < 4; ++k) {
                const float one = rock[size_t(z + NeighborZ[k]) * TileCells + size_t(x + NeighborX[k])];
                const float other = rock[size_t(z - NeighborZ[k]) * TileCells + size_t(x - NeighborX[k])];
                if (one < rock[i] && other < rock[i]) worst = std::max(worst, double(rock[i] - (std::max(one, other) + FinSlender * NeighborReach[k] * float(cell))));
            }
        }
    return worst;
}

// Thick glacial fill lies in hollows of the rock: the Alpine troughs and basins the ice carved
// below their outlets hold tens to hundreds of metres of it (Preusser, Reitner and Schlüchter
// 2010, docs/credits/reference-data.md). This is the share of a tile's cells holding more than
// `thick` m of loose cover on rock that stands more than `rise` m above the mean rock of the
// square `reach` cells to either side; near the tile's edge the square shrinks to stay centred.
double perchedShare(const Tile& tile, double thick, double rise, int reach) {
    constexpr int n = TileCells;
    std::vector<double> sum(size_t(n + 1) * (n + 1), 0.0);   // summed rock over [0, x) × [0, z)
    const auto at = [&](int x, int z) -> double& { return sum[size_t(z) * (n + 1) + size_t(x)]; };
    for (int z = 0; z < n; ++z)
        for (int x = 0; x < n; ++x) at(x + 1, z + 1) = tile.now.rock[size_t(z) * n + size_t(x)] + at(x, z + 1) + at(x + 1, z) - at(x, z);
    int perched = 0;
    for (int z = 0; z < n; ++z)
        for (int x = 0; x < n; ++x) {
            const size_t i = size_t(z) * n + size_t(x);
            if (double(tile.now.sediment[0][i]) + tile.now.sediment[1][i] + tile.now.sediment[2][i] <= thick) continue;
            // A square cut by the edge would lean into the tile and judge a slope as a rise.
            const int r = std::min({reach, x, n - 1 - x, z, n - 1 - z});
            const double around = (at(x + r + 1, z + r + 1) - at(x - r, z + r + 1) - at(x + r + 1, z - r) + at(x - r, z - r)) / double((2 * r + 1) * (2 * r + 1));
            perched += tile.now.rock[i] > around + rise;
        }
    return double(perched) / (double(n) * n);
}

BlockSpec canyon(Material rock, double sound, int steps) {
    BlockSpec spec;
    spec.level = Level::Site, spec.rock = rock, spec.sound = sound;
    spec.height = 200, spec.floorHalf = 12, spec.steps = steps;
    return spec;
}

} // namespace

// What a wall may do, on ground where the answer is known beforehand.
void testRelief() {
    // The strength the slopes are judged by: sound granite stands as a wall of the order of a hundred
    // metres and massive granite of a few hundred; over a kilometre both lean back towards their
    // friction angle; shale holds neither. No rock holds a steeper mean slope over a longer run.
    expectLandscape(holds(Material::Granite, 1) > 50 && holds(Material::Granite, 1) < 150, "the wall granite holds is off", holds(Material::Granite, 1));
    expectLandscape(holds(Material::Granite, 1, 4) > 180 && holds(Material::Granite, 1, 4) < 350, "the wall massive granite holds is off", holds(Material::Granite, 1, 4));
    expectLandscape(degreesOver(Material::Granite, 1000) > 34 && degreesOver(Material::Granite, 1000) < 46, "a kilometre of granite slope stands at the wrong angle", degreesOver(Material::Granite, 1000));
    expectLandscape(holds(Material::Shale, 1) < 15 && degreesOver(Material::Shale, 1000) < 25, "shale holds a wall or a steep mountainside", degreesOver(Material::Shale, 1000));
    for (int id = 0; id < MaterialCount; ++id) {
        if (definitionOf(Material(id)).massCohesion <= 0) continue;
        for (double run = 1; run < 1e5; run *= 2) {
            expectLandscape(holds(Material(id), 2 * run) >= holds(Material(id), run), "a longer run holds a smaller drop", id);
            expectLandscape(holds(Material(id), 2 * run) / (2 * run) <= holds(Material(id), run) / run * 1.0001, "a longer run holds a steeper slope", id);
        }
        // One cell of the Local level cannot stand at more than the angle its height allows.
        expectLandscape(degreesOver(Material(id), 64, 4) < 82, "a 64 m cell of the strongest rock stands near vertical", degreesOver(Material(id), 64, 4));
    }

    // Ground that has gathered no channel is lowered by the water it has. A plane without rain keeps
    // its rock; gentle granite under rain loses metres to tens of metres in a million years, and its
    // mantle never lends the rock under it its own erodibility.
    PlaneSpec gentle;
    gentle.level = Level::Region, gentle.rock = Material::Granite, gentle.slope = 0.002, gentle.steps = 5, gentle.rain = 0;
    const double dry = erodedFrom(replayPlane(gentle));
    expectLandscape(dry < 0.01, "a plane without rain was lowered", dry);
    gentle.rain = 0.9;
    const double perMyr = erodedFrom(replayPlane(gentle)) / (gentle.steps * RegionStep / Myr);
    expectLandscape(perMyr > 1 && perMyr < 40, "gentle granite under rain is lowered at the wrong pace", perMyr);

    // Massive granite cut by a river: a wall stands, and no bare cell stands higher above a neighbour
    // than a fresh face of its rock holds.
    Domain strong = replayBlock(canyon(Material::Granite, 4, 12));
    expectLandscape(tallestFace(strong, std::tan(60 / DegreesPerRadian)) > 80, "massive granite does not hold a wall", tallestFace(strong, std::tan(60 / DegreesPerRadian)));
    {
        FlowScratch scratch;
        shapeSlopes(strong, scratch);
        expectLandscape(worstFace(strong, 4) < 1.02, "a face stands higher than its rock holds", worstFace(strong, 4));
    }
    // The same canyon twice is the same canyon.
    const Domain again = replayBlock(canyon(Material::Granite, 4, 12));
    expectLandscape(again.ground.rock == replayBlock(canyon(Material::Granite, 4, 12)).ground.rock, "a block replayed twice gives two results");

    // Left to its slopes alone, a wall higher than its rock holds comes down to what it holds, and
    // what fell lies under it at the angle debris rests at. Nothing is lost on the way.
    BlockSpec loose = canyon(Material::Granite, 1, 10);
    loose.river = false, loose.height = 180, loose.floorHalf = 30;
    Domain fallen = blockDomain(loose);
    FlowScratch scratch;
    const double before = groundIn(fallen);
    for (int step = 0; step < loose.steps; ++step) stepBlock(fallen, scratch, loose);
    const double area = fallen.cell * fallen.cell, moved = fallen.ledger.failed / area;
    expectLandscape(moved > 1e5, "a wall twice as high as granite holds did not fail", moved);
    expectLandscape(std::abs(before - groundIn(fallen) - scratch.left / area) < 2e-3 * moved, "slope processes lost or made ground", before - groundIn(fallen) - scratch.left / area);
    floodLevels(fallen, scratch);
    const Mosaic apron = mosaicOf(fallen);
    const CoverShares cover = coverShares(apron, slopeField(apron), steepestFall(apron));
    expectLandscape(cover.talusAngle.count > 500, "a failed wall left no talus", double(cover.talusAngle.count));
    // The body of an apron rests at repose. Its steepest twentieth does not yet: what the last
    // round of settleDebris leaves on cells the pass had already visited stands until the next step.
    expectLandscape(cover.talusAngle.p50 > 28 && cover.talusAngle.p50 < 39, "talus does not lie at its angle of repose", cover.talusAngle.p50);

    // Shale holds no wall.
    BlockSpec weak = loose;
    weak.rock = Material::Shale;
    Domain soft = replayBlock(weak);
    expectLandscape(tallestFace(soft, std::tan(60 / DegreesPerRadian)) < 15, "shale holds a wall", tallestFace(soft, std::tan(60 / DegreesPerRadian)));

}

// Strong beds over weak ones give a wall in steps: many short faces, none of them the whole height.
void testReliefBeds() {
    BlockSpec bedded = canyon(Material::Sandstone, 2, 20);
    bedded.weak = Material::Shale, bedded.bedThickness = 24;
    const Domain steps = replayBlock(bedded);
    const Mosaic stepped = mosaicOf(steps);
    const CliffStats cliffs = cliffInventory(stepped, steepestFall(stepped));
    expectLandscape(cliffs.faces > 40 && cliffs.height.p50 > 5 && cliffs.height.p50 < 50, "bedded rock did not break into steps", cliffs.height.p50);
    expectLandscape(tallestFace(steps, std::tan(60 / DegreesPerRadian)) < 0.6 * bedded.height, "bedded rock stands as one wall", tallestFace(steps, std::tan(60 / DegreesPerRadian)));
    // What fell from the steps lies under them at repose; it never stands as a column of debris.
    const LooseStand debris = looseStand(steps);
    expectLandscape(debris.unsupported < 2 * steps.cell, "debris stands steeper than its repose", debris.unsupported);
    expectLandscape(debris.column < columnLimit(steps.cell), "debris stands as a column", debris.column);
    expectLandscape(debris.thickest < bedded.height, "debris piles higher than the wall it fell from", debris.thickest);
}

// Loose cover on finished tiles of an ordinary world rests at its angle of repose: no cell holds
// more than a few metres of cover above what repose lets it lean on its lowest neighbour, and none
// stands as a column above all eight neighbours (`columnLimit`), and no fin of rock stands beyond
// the model's rule (`finExcess`). What leaves a tile as sediment it eroded or took in.
void testReliefCover() {
    World& world = testWorld();
    for (const Level level : {Level::Local, Level::Site}) {
        const double cell = specOf(level).cell;
        const Tile& tile = *world.atlas.require(tileAt(level, testFocus()));
        const LooseStand stand = looseStand(tile, cell);
        expectLandscape(stand.unsupported < std::max(4.0, 0.25 * cell), "loose cover stands steeper than its repose on a finished tile", stand.unsupported);
        expectLandscape(stand.column < columnLimit(cell), "a finished tile carries a column of loose cover", stand.column);
        const double fin = finExcess(tile, cell);
        expectLandscape(fin <= 0, "a fin of rock on a finished tile stands higher over the rock either side than it holds", fin);
        expectLandscape(sendsNoMore(tile.ledger), "a tile sends out more sediment than it eroded and took in", tile.ledger.sedimentOut / (tile.ledger.eroded + tile.ledger.sedimentIn + 1));
    }
}

// A Site tile of the present world under an Alpine range the glaciers went over: what the last ice
// left rests at repose like other cover, and no fin of rock stands beyond the model's rule. Both are
// what an ice-sheet's Leave pass and the fins its last steps bared used to leave. The
// place is a trough wall on seed 42 (`terra view` from 5606144, 10107264 towards it).
void testReliefGlaciatedSite() {
    World& world = testWorldPresent();
    const Tile& tile = *world.atlas.require(tileAt(Level::Site, {5605504, 10105024}));
    const double cell = specOf(Level::Site).cell;
    float iceAge = 0;
    for (const float ice : tile.iceAge) iceAge = std::max(iceAge, ice);
    expectLandscape(iceAge > 50, "the glaciated Site tile saw no glacier", iceAge);
    const LooseStand stand = looseStand(tile, cell);
    expectLandscape(stand.unsupported < 4, "loose cover stands steeper than its repose on a glaciated Site tile", stand.unsupported);
    expectLandscape(stand.column < columnLimit(cell), "a glaciated Site tile carries a column of loose cover", stand.column);
    // Thick cover rests in the hollows of the rock, not on what stands above them. A Site takes its
    // troughs from its Local parent, the narrowest of them a parent cell across, so a cell's rock is
    // judged against one parent cell to either side, with 2 m to spare so that a floor flat across
    // that square does not count by its roughness. Thick is 20 m, beyond the few metres a slope or
    // a sheet's bed keeps. Moraine and esker crests may still rest on rises: 1 % of the tile is a
    // crest under three cells wide across all of it. A mantle of 50–210 m laid over 38 % of this
    // tile, rises and slopes alike, puts 3 % there; the trough fills of the present world under 0.1 %.
    const double perched = perchedShare(tile, 20, 2, int(specOf(Level::Local).cell / cell));
    expectLandscape(perched < 0.01, "thick loose cover lies on rock standing above its surroundings", perched);
    // No fin of rock stands above the rock either side of it by more than the model lets one stand:
    // `FinSlender` times the run, judged as `toppleFins` judges it.
    const double fin = finExcess(tile, cell);
    std::printf("relief: glaciated Site column %.2f m, perched %.4f, fin beyond the rule %.3f m\n", stand.column, perched, std::max(fin, 0.0));
    expectLandscape(fin <= 0, "a fin of rock stands higher over the rock either side than it holds", fin);
}

// A Local tile on a coast where rivers that cross finished neighbours reach the sea: what leaves it
// as sediment it eroded or took in. The load a finished neighbour's record carries into its own sea
// is that neighbour's, and the tile's plume must not take it again.
void testReliefLedger() {
    World& world = testWorldPresent();
    const TileLedger& ledger = world.atlas.require({Level::Local, 705, 261})->ledger;
    std::printf("relief: coast tile 705 261 eroded %.3g m3, took in %.3g, sent out %.3g\n", ledger.eroded, ledger.sedimentIn, ledger.sedimentOut);
    expectLandscape(ledger.eroded > 0 && ledger.sedimentOut > 0, "the coast tile neither eroded nor sent out sediment", ledger.eroded);
    expectLandscape(sendsNoMore(ledger), "a coast tile sends out more sediment than it eroded and took in", ledger.sedimentOut / (ledger.eroded + ledger.sedimentIn + 1));
}
