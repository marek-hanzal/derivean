#include "planet/fn/Owner.hpp"

#include "core/service/Workers.hpp"
#include "geometry/fn/Candidates.hpp"
#include "geometry/fn/SpherePolygon.hpp"
#include "planet/fn/Coupling.hpp"
#include "planet/fn/Pieces.hpp"

#include <algorithm>
#include <functional>

namespace derivean::sim {
namespace {

// A cloud-in-cell candidate's overlap with a cell, normalised as exactCoupling normalises it, lies in
// [0, min(a_k, A_c) · (1 + BoundMargin)]: the overlap is the footprint clipped to the cell, so it exceeds
// neither, the normalising scales it by a_k / Σ with Σ within 1e-9 of a_k (exactCoupling), and the margin
// covers that. An exactly coupled piece's overlap is its weight. Codex's default bound is [0, a_k] plus
// a margin (DREV-CLAUDE-008-06); taking the cell's area too decides nothing more (where a_k ≥ A_c either
// bound exceeds any overlap). A narrower bound is a step of its own, with the bound measured.
constexpr double BoundMargin = 1e-6;
constexpr int32_t Undecided = -2;
constexpr int Block = 64;          // items a block of gathered output takes
constexpr int CellGrain = 1024;    // cells a pool range takes at least
constexpr int MeasureGrain = 64;   // cells measured again a pool range takes at least

struct Verdict {
    int32_t owner = Undecided;   // plate, -1 free, or Undecided
    int32_t piece = -1;          // the piece whose lower bound decides a plate
    double least = 0;            // m², that bound
};

double upperOf(const CrustPiece& piece, double cell) { return std::min(piece.area, cell) * (1 + BoundMargin); }

// The owner the bounds decide for cell c: the plate of the piece with the largest lower bound (the lower
// key on a tie) when that bound reaches OwnedShare and no piece of another plate can cover as much (one
// of a higher key may cover as much: it loses the tie), free when no piece can reach OwnedShare.
Verdict verdictOf(const Globe& globe, const CellCandidates& candidates, int32_t c) {
    const Coupling& coupling = globe.coupling;
    const double area = globe.grid->area[size_t(c)], owned = OwnedShare * area;
    Verdict verdict;
    double most = 0;   // the largest upper bound
    for (int32_t s = coupling.cellStart[size_t(c)]; s < coupling.cellStart[size_t(c) + 1]; ++s) {
        const PieceWeight& w = coupling.byCell[size_t(s)];
        if (!coupling.exact[size_t(w.piece)]) continue;
        if (w.area > verdict.least) verdict.least = w.area, verdict.piece = w.piece;
        most = std::max(most, w.area);
    }
    for (int32_t s = candidates.start[size_t(c)]; s < candidates.start[size_t(c) + 1]; ++s)
        most = std::max(most, upperOf(globe.pieces[size_t(candidates.pieces[size_t(s)])], area));
    if (verdict.piece < 0 || verdict.least < owned) {
        verdict.owner = most < owned ? -1 : Undecided;
        return verdict;
    }
    const int32_t plate = globe.pieces[size_t(verdict.piece)].plate;
    const auto loses = [&](int32_t k, double upper) {
        return globe.pieces[size_t(k)].plate == plate || upper < verdict.least || (upper == verdict.least && k > verdict.piece);
    };
    for (int32_t s = coupling.cellStart[size_t(c)]; s < coupling.cellStart[size_t(c) + 1]; ++s) {
        const PieceWeight& w = coupling.byCell[size_t(s)];
        if (coupling.exact[size_t(w.piece)] && !loses(w.piece, w.area)) return verdict;
    }
    for (int32_t s = candidates.start[size_t(c)]; s < candidates.start[size_t(c) + 1]; ++s) {
        const int32_t k = candidates.pieces[size_t(s)];
        if (!loses(k, upperOf(globe.pieces[size_t(k)], area))) return verdict;
    }
    verdict.owner = plate;
    return verdict;
}

// Runs `body` over [0, count) in ranges on the pool where there is one. A body writes only its own
// slots and waits for nothing (Workers::Leaf).
void forRanges(Workers* workers, int count, int grain, const std::function<void(int, int)>& body) {
    if (workers) workers->parallelFor(count, body, grain);
    else body(0, count);
}

// Appends to `all`, item after item, what `each(i, out, scratch)` appends for every i of [0, count),
// with `start` per item + 1 into `all`. The pool takes the items in fixed blocks, each gathered on its
// own, so the order is the items' whatever the threads.
template <class Scratch, class T, class Each>
void gather(Workers* workers, int count, std::vector<T>& all, std::vector<int32_t>& start, const Each& each) {
    const int blocks = (count + Block - 1) / Block;
    std::vector<std::vector<T>> parts(static_cast<size_t>(blocks));
    start.assign(size_t(count) + 1, 0);
    forRanges(workers, blocks, 1, [&](int begin, int end) {
        Scratch scratch;
        for (int b = begin; b < end; ++b)
            for (int i = b * Block; i < std::min(count, (b + 1) * Block); ++i) {
                each(i, parts[size_t(b)], scratch);
                start[size_t(i) + 1] = int32_t(parts[size_t(b)].size());
            }
    });
    start[0] = int32_t(all.size());
    for (int b = 0; b < blocks; ++b) {
        const int32_t base = int32_t(all.size());
        for (int i = b * Block; i < std::min(count, (b + 1) * Block); ++i) start[size_t(i) + 1] += base;
        all.insert(all.end(), parts[size_t(b)].begin(), parts[size_t(b)].end());
    }
}

struct Flood {
    std::vector<int> found, work;
};
struct Weigh {
    std::vector<CellWeight> weights;
    std::vector<int> cells, work;
};

} // namespace

CellCandidates candidatesOf(const Globe& globe, Workers* workers) {
    const SphereGrid& grid = *globe.grid;
    const size_t n = globe.pieces.size();
    std::vector<int32_t> pieceStart, cells;
    gather<Flood>(workers, int(n), cells, pieceStart, [&](int k, std::vector<int32_t>& out, Flood& flood) {
        if (globe.coupling.exact[size_t(k)]) return;
        candidateCells(grid, capOf(footprintOf(grid, globe.pieces[size_t(k)])), flood.found, flood.work);
        out.insert(out.end(), flood.found.begin(), flood.found.end());
    });
    CellCandidates candidates;
    candidates.start.assign(size_t(grid.cells) + 1, 0);
    for (const int32_t c : cells) ++candidates.start[size_t(c) + 1];
    for (int c = 0; c < grid.cells; ++c) candidates.start[size_t(c) + 1] += candidates.start[size_t(c)];
    candidates.pieces.resize(cells.size());
    std::vector<int32_t> fill(candidates.start.begin(), candidates.start.end() - 1);
    for (size_t k = 0; k < n; ++k)   // in key order, so each cell's list is too
        for (int32_t s = pieceStart[k]; s < pieceStart[k + 1]; ++s) candidates.pieces[size_t(fill[size_t(cells[size_t(s)])]++)] = int32_t(k);
    return candidates;
}

void needOf(const Globe& globe, const CellCandidates& candidates, int32_t c, std::vector<uint8_t>& need) {
    const Coupling& coupling = globe.coupling;
    for (int32_t s = coupling.cellStart[size_t(c)]; s < coupling.cellStart[size_t(c) + 1]; ++s)
        if (coupling.exact[size_t(coupling.byCell[size_t(s)].piece)]) need[size_t(coupling.byCell[size_t(s)].piece)] = 1;
    for (int32_t s = candidates.start[size_t(c)]; s < candidates.start[size_t(c) + 1]; ++s) need[size_t(candidates.pieces[size_t(s)])] = 1;
}

void fillReal(const Globe& globe, const std::vector<uint8_t>& need, RealWeights& real, Workers* workers) {
    const Coupling& coupling = globe.coupling;
    std::vector<int32_t> list;
    for (size_t k = 0; k < need.size(); ++k)
        if (need[k] && real.begin[k] < 0) list.push_back(int32_t(k));
    std::vector<int32_t> start;
    gather<Weigh>(workers, int(list.size()), real.weights, start, [&](int i, std::vector<CellWeight>& out, Weigh& weigh) {
        const size_t k = size_t(list[size_t(i)]);
        if (coupling.exact[k]) {
            out.insert(out.end(), coupling.byPiece.begin() + coupling.pieceStart[k], coupling.byPiece.begin() + coupling.pieceStart[k + 1]);
        } else {
            exactCoupling(*globe.grid, globe.pieces[k], weigh.weights, weigh.cells, weigh.work);
            out.insert(out.end(), weigh.weights.begin(), weigh.weights.end());
        }
    });
    for (size_t i = 0; i < list.size(); ++i) real.begin[size_t(list[i])] = start[i], real.end[size_t(list[i])] = start[i + 1];
}

void realEntriesOf(const Globe& globe, const CellCandidates& candidates, int32_t c, const RealWeights& real, std::vector<int32_t>& pieces, std::vector<PieceWeight>& entries) {
    const Coupling& coupling = globe.coupling;
    pieces.clear();
    for (int32_t s = coupling.cellStart[size_t(c)]; s < coupling.cellStart[size_t(c) + 1]; ++s)
        if (coupling.exact[size_t(coupling.byCell[size_t(s)].piece)]) pieces.push_back(coupling.byCell[size_t(s)].piece);
    const size_t exact = pieces.size();
    pieces.insert(pieces.end(), candidates.pieces.begin() + candidates.start[size_t(c)], candidates.pieces.begin() + candidates.start[size_t(c) + 1]);
    std::inplace_merge(pieces.begin(), pieces.begin() + std::ptrdiff_t(exact), pieces.end());   // both in key order, disjoint
    for (const int32_t k : pieces) {
        require(real.begin[size_t(k)] >= 0, "a piece that can reach a cell measured again has no real weights", double(k));
        for (int32_t s = real.begin[size_t(k)]; s < real.end[size_t(k)]; ++s) {
            const CellWeight& w = real.weights[size_t(s)];
            if (w.cell == c && w.area > 0) entries.push_back({k, w.area});
        }
    }
}

void classify(const Globe& globe, int32_t c, const PieceWeight* begin, const PieceWeight* end, PlateRegions& regions, std::vector<double>& covered) {
    const double area = globe.grid->area[size_t(c)];
    int32_t best = -1;
    double most = 0, own = 0;
    for (const PieceWeight* w = begin; w != end; ++w)
        if (w->area > most) most = w->area, best = w->piece;
    regions.dominant[size_t(c)] = best, regions.owner[size_t(c)] = -1, covered[size_t(c)] = 0;
    if (best < 0 || most < OwnedShare * area) return;
    const int32_t plate = globe.pieces[size_t(best)].plate;
    for (const PieceWeight* w = begin; w != end; ++w)
        if (globe.pieces[size_t(w->piece)].plate == plate) own += w->area;
    regions.owner[size_t(c)] = plate, covered[size_t(c)] = std::min(own, area);
}

// Where the bounds decide the owner the coupling's weights give, the coupling's classification stands,
// its `dominant` and `covered` too: they decide nothing for a plate in one region (its area is not
// weighed), and a plate in two regions is classified again by real overlaps (planet/fn/Regions). A
// cloud-in-cell piece can weigh a cell its footprint does not reach (the corner of its 2 × 2 stencil, or
// across a face edge where the stencil keeps to its face), so the bounds, which only candidates enter,
// can decide another owner than the weights: that cell is classified by real overlaps too.
void classifyCells(const Globe& globe, const CellCandidates& candidates, PlateRegions& regions, std::vector<double>& covered, Workers* workers) {
    const Coupling& coupling = globe.coupling;
    const int cells = globe.grid->cells;
    std::vector<uint8_t> again(size_t(cells), 0);
    forRanges(workers, cells, CellGrain, [&](int begin, int end) {
        const PieceWeight* list = coupling.byCell.data();
        for (int32_t c = begin; c < end; ++c) {
            classify(globe, c, list + coupling.cellStart[size_t(c)], list + coupling.cellStart[size_t(c) + 1], regions, covered);
            const Verdict verdict = verdictOf(globe, candidates, c);
            again[size_t(c)] = verdict.owner == Undecided || verdict.owner != regions.owner[size_t(c)];
        }
    });
    std::vector<int32_t> measure;
    std::vector<uint8_t> need(globe.pieces.size(), 0);
    for (int32_t c = 0; c < cells; ++c)
        if (again[size_t(c)]) measure.push_back(c), needOf(globe, candidates, c, need);
    fillReal(globe, need, regions.real, workers);
    forRanges(workers, int(measure.size()), MeasureGrain, [&](int begin, int end) {
        std::vector<int32_t> pieces;
        std::vector<PieceWeight> entries;
        for (int i = begin; i < end; ++i) {
            const int32_t c = measure[size_t(i)];
            entries.clear();
            realEntriesOf(globe, candidates, c, regions.real, pieces, entries);
            classify(globe, c, entries.data(), entries.data() + entries.size(), regions, covered);
        }
    });
}

} // namespace derivean::sim
