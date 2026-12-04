#include "tectonics/fn/SubductionInternal.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "petrology/constant/Crust.hpp"
#include "tectonics/fn/SlabPath.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {

void buildTrenchShadowMap(const SubductionContext& scx, std::span<const double> compression,
                          std::span<const uint8_t> openedCells, bool anyDisconnectedCell,
                          core::Workers* workers, SubductionScratch& sc, SubductionTotals& totals) {
    const grid::IcoGrid& grid = *scx.grid;
    const int n = grid.cells;
    auto& paths = scx.tectonics.underthrust;
    const auto& slabWater = scx.tectonics.slabWater;
    const auto& slabPullMass = scx.tectonics.slabPullMass;

    const std::size_t pathSlotSize = (!compression.empty() || !paths.empty()) ? grid.edges.size() : 0;
    sc.pathSlot.resize(pathSlotSize);
    if (pathSlotSize > 0) {
        const auto clearPathSlot = [&](int begin, int end) {
            std::fill(sc.pathSlot.begin() + begin, sc.pathSlot.begin() + end, -1);
        };
        if (workers && pathSlotSize >= 12288) workers->parallelFor(int(pathSlotSize), clearPathSlot, 4096);
        else clearPathSlot(0, int(pathSlotSize));
    }

    constexpr double PullingStrengthBaseM = mantle::MantleUpperLayerDepthM / petrology::SlabDescent;
    sc.activeDonor.resize(std::size_t(n));
    sc.overridingCell.resize(std::size_t(n));
    sc.donorDir.resize(std::size_t(n));
    sc.shadowed.resize(std::size_t(n));
    sc.establishedMask.resize(std::size_t(n));
    sc.hasDeepSlab.resize(std::size_t(n));
    sc.donorStrength.resize(std::size_t(n));
    sc.overridingStrength.resize(std::size_t(n));
    sc.shadowStrength.resize(std::size_t(n));
    sc.shadowDir.resize(std::size_t(n));

    const int blockCount = (n + SubductionBlockSize - 1) / SubductionBlockSize;
    if (sc.blockOuts.size() != std::size_t(blockCount)) sc.blockOuts.resize(std::size_t(blockCount));
    for (auto& out : sc.blockOuts) out.reset();

    const bool hasCompressionInit = !compression.empty();
    const bool hasSlabPullInit = !slabPullMass.empty();
    const bool hasSlabWaterInit = !slabWater.empty();
    const auto buildTrenchState = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            auto& hits = sc.blockOuts[std::size_t(b)].overridingHits;
            auto& donors = sc.blockOuts[std::size_t(b)].activeDonors;
            const int first = b * SubductionBlockSize;
            const int last = std::min(first + SubductionBlockSize, n);
            for (int i = first; i < last; ++i) {
                sc.overridingCell[std::size_t(i)] = 0;
                sc.overridingStrength[std::size_t(i)] = 0.0;
                sc.shadowed[std::size_t(i)] = 0;
                sc.shadowStrength[std::size_t(i)] = 0.0;
                sc.shadowDir[std::size_t(i)] = {};
                const uint8_t deg = grid.degree[std::size_t(i)];
                uint8_t mask = 0, deepFlag = 0, donor = 0;
                geometry::Vec3 dirSum{};
                for (uint8_t k = 0; k < deg; ++k) {
                    const double slabBas = scx.tectonics.slabBasalt[std::size_t(i)][k];
                    const double pullMass = hasSlabPullInit ? slabPullMass[std::size_t(i)][k] : 0.0;
                    if (slabBas > 0.0 || pullMass != 0.0
                        || (hasSlabWaterInit && (slabWater[std::size_t(i)][k].shallow != 0.0
                                                 || slabWater[std::size_t(i)][k].buried != 0.0))) {
                        deepFlag = 1;
                    }
                    const int over = grid.neighbors[std::size_t(i)][k];
                    const bool disconnected = sc.columns[std::size_t(i)].lidM <= 0.0 || sc.columns[std::size_t(over)].lidM <= 0.0
                        || (!openedCells.empty() && (openedCells[std::size_t(i)] || openedCells[std::size_t(over)]));
                    const bool pullActive = !disconnected && pullMass > 0.0
                        && pullMass > sc.columns[std::size_t(i)].activePullKgPerM * grid.edges[std::size_t(grid.cellEdges[std::size_t(i)][k])].length;
                    const bool est = !disconnected && (hasCompressionInit ? (pullActive && slabBas > 0.0) : (slabBas > 0.0));
                    if (est) mask |= uint8_t(1u << k);
                    if (pullActive) {
                        donor = 1;
                        dirSum = dirSum + (grid.centre[std::size_t(over)] - grid.centre[std::size_t(i)]);
                        hits.push_back(over);
                    }
                }
                sc.establishedMask[std::size_t(i)] = mask;
                sc.hasDeepSlab[std::size_t(i)] = deepFlag;
                sc.activeDonor[std::size_t(i)] = donor;
                sc.donorStrength[std::size_t(i)] = donor ? PullingStrengthBaseM : 0.0;
                sc.donorDir[std::size_t(i)] = donor ? dirSum : geometry::Vec3{};
                if (donor) donors.push_back(i);
            }
        }
    };
    if (workers && n >= 4096 && blockCount > 1) workers->parallelFor(blockCount, buildTrenchState);
    else buildTrenchState(0, blockCount);

    sc.activeDonorList.clear();
    for (const auto& out : sc.blockOuts) {
        for (int32_t d : out.activeDonors) sc.activeDonorList.push_back(d);
        for (int32_t over : out.overridingHits) {
            sc.overridingCell[std::size_t(over)] = 1;
            sc.overridingStrength[std::size_t(over)] = PullingStrengthBaseM;
        }
    }
    if (!paths.empty()) {
        constexpr std::size_t ScanBlockSize = 1024;
        const int scanBlocks = int((paths.size() + ScanBlockSize - 1) / ScanBlockSize);
        if (sc.pathShadowBlocks.size() != std::size_t(scanBlocks)) sc.pathShadowBlocks.resize(std::size_t(scanBlocks));
        for (auto& v : sc.pathShadowBlocks) v.clear();
        const auto scanPaths = [&](int bBegin, int bEnd) {
            for (int b = bBegin; b < bEnd; ++b) {
                auto& hits = sc.pathShadowBlocks[std::size_t(b)];
                const std::size_t first = std::size_t(b) * ScanBlockSize;
                const std::size_t last = std::min(first + ScanBlockSize, paths.size());
                for (std::size_t slot = first; slot < last; ++slot) {
                    const auto& contact = paths[slot];
                    if (contact.path.pending.empty()) continue;
                    if (!anyDisconnectedCell) sc.pathSlot[std::size_t(contact.edge)] = int(slot);
                    const double farM = contact.path.pending.front().farM;
                    const auto& e = grid.edges[std::size_t(contact.edge)];
                    const int donor = contact.donor;
                    const int over = e.left == donor ? e.right : e.left;
                    if (sc.columns[std::size_t(donor)].lidM <= 0.0 || sc.columns[std::size_t(over)].lidM <= 0.0
                        || (!openedCells.empty() && (openedCells[std::size_t(donor)] || openedCells[std::size_t(over)])))
                        continue;
                    const bool pulling = contact.path.signedAttachedKg > 0.0
                        && contact.path.signedAttachedKg > sc.columns[std::size_t(donor)].activePullKgPerM * e.length;
                    const double strength = pulling ? PullingStrengthBaseM : farM;
                    if (strength > 0.0) hits.push_back({donor, over, strength});
                }
            }
        };
        if (workers && paths.size() >= 1024 && scanBlocks > 1) workers->parallelFor(scanBlocks, scanPaths);
        else scanPaths(0, scanBlocks);
        for (const auto& hits : sc.pathShadowBlocks) {
            for (const auto& h : hits) {
                if (!sc.activeDonor[std::size_t(h.donor)]) {
                    sc.activeDonor[std::size_t(h.donor)] = 1;
                    sc.activeDonorList.push_back(h.donor);
                }
                sc.overridingCell[std::size_t(h.over)] = 1;
                sc.donorStrength[std::size_t(h.donor)] = std::max(sc.donorStrength[std::size_t(h.donor)], h.strength);
                sc.overridingStrength[std::size_t(h.over)] = std::max(sc.overridingStrength[std::size_t(h.over)], h.strength);
                sc.donorDir[std::size_t(h.donor)] = sc.donorDir[std::size_t(h.donor)] + (grid.centre[std::size_t(h.over)] - grid.centre[std::size_t(h.donor)]);
            }
        }
    }

    sc.waveFrontier.clear();
    sc.nextWaveFrontier.clear();
    int maxShadowHops = 1;
    if (!sc.activeDonorList.empty()) {
        std::sort(sc.activeDonorList.begin(), sc.activeDonorList.end());
        sc.waveFrontier.reserve(sc.activeDonorList.size() * 2);
        for (int32_t i : sc.activeDonorList) {
            const double dLen = length(sc.donorDir[std::size_t(i)]);
            if (dLen <= 0.0) continue;
            const double srcShadowM = outerRiseFlexuralHalfWaveM(sc.columns[std::size_t(i)].intactTeM);
            if (!(srcShadowM > 0.0)) continue;
            const double srcMaxChord = srcShadowM / geometry::PlanetRadius;
            maxShadowHops = std::max(maxShadowHops, std::max(1, int(std::ceil(srcShadowM / std::max(1.0, grid.meanSpacing)))));
            const geometry::Vec3 dir = sc.donorDir[std::size_t(i)] * (1.0 / dLen);
            const double srcStrength = sc.donorStrength[std::size_t(i)];
            for (uint8_t k = 0; k < grid.degree[std::size_t(i)]; ++k) {
                const int nb = grid.neighbors[std::size_t(i)][k];
                const geometry::Vec3 step = grid.centre[std::size_t(nb)] - grid.centre[std::size_t(i)];
                const double sLen = length(step);
                // Watts (2001) §3.6 / Turcotte & Schubert (2014) §3.16: any positive flexural outer-rise
                // half-wave always shadows the immediately trailing 1-ring neighbor (preventing sub-grid
                // parallel trench duplication on thin plates where pi*alpha < chord), while multi-hop
                // propagation below enforces the exact chord radius srcMaxChord.
                if (sLen <= 0.0 || dot(step, dir) >= 0.0) continue;
                if (!sc.shadowed[std::size_t(nb)] || srcStrength > sc.shadowStrength[std::size_t(nb)]) {
                    sc.shadowed[std::size_t(nb)] = 1;
                    sc.shadowStrength[std::size_t(nb)] = std::max(sc.shadowStrength[std::size_t(nb)], srcStrength);
                    if (sLen <= srcMaxChord) sc.waveFrontier.push_back({nb, i, srcStrength});
                }
                sc.shadowDir[std::size_t(nb)] = sc.shadowDir[std::size_t(nb)] + dir;
            }
        }
    }
    for (int hop = 1; hop < maxShadowHops && !sc.waveFrontier.empty(); ++hop) {
        sc.nextWaveFrontier.clear();
        for (const auto& node : sc.waveFrontier) {
            const int32_t src = node.src;
            const double dLen = length(sc.donorDir[std::size_t(src)]);
            if (dLen <= 0.0) continue;
            const double srcMaxChord = outerRiseFlexuralHalfWaveM(sc.columns[std::size_t(src)].intactTeM) / geometry::PlanetRadius;
            if (!(srcMaxChord > 0.0)) continue;
            const geometry::Vec3 dir = sc.donorDir[std::size_t(src)] * (1.0 / dLen);
            const geometry::Vec3 srcPos = grid.centre[std::size_t(src)];
            const int32_t cur = node.cell;
            for (uint8_t k = 0; k < grid.degree[std::size_t(cur)]; ++k) {
                const int nb = grid.neighbors[std::size_t(cur)][k];
                const geometry::Vec3 fromSrc = grid.centre[std::size_t(nb)] - srcPos;
                const double distChord = length(fromSrc);
                if (distChord <= 0.0 || distChord > srcMaxChord || dot(fromSrc, dir) >= 0.0) continue;
                if (!sc.shadowed[std::size_t(nb)] || node.strength > sc.shadowStrength[std::size_t(nb)]) {
                    sc.shadowed[std::size_t(nb)] = 1;
                    sc.shadowStrength[std::size_t(nb)] = std::max(sc.shadowStrength[std::size_t(nb)], node.strength);
                    sc.nextWaveFrontier.push_back({nb, src, node.strength});
                }
                sc.shadowDir[std::size_t(nb)] = sc.shadowDir[std::size_t(nb)] + dir;
            }
        }
        sc.waveFrontier.swap(sc.nextWaveFrontier);
    }

    if (anyDisconnectedCell) {
        for (std::size_t slot = 0; slot < paths.size(); ++slot) {
            auto& contact = paths[slot];
            if (contact.path.pending.empty()) continue;
            const auto& edge = grid.edges[contact.edge];
            const bool disconnected = sc.columns[edge.left].lidM <= 0.0 || sc.columns[edge.right].lidM <= 0.0
                || (!openedCells.empty() && (openedCells[edge.left] || openedCells[edge.right]));
            if (!disconnected) { sc.pathSlot[contact.edge] = int(slot); continue; }
            const auto rock = slabPathInventory(contact.path);
            totals.recycledBasalt += rock.basalt + rock.basaltSediment + rock.residue;
            totals.sinkingFelsic += rock.felsicSediment;
            totals.retainedWater += rock.shallowWater + rock.buriedWater + rock.shallowFluidWater + rock.buriedFluidWater;
            totals.detachedCarbon += rock.carbonateMol;
            contact.path.pending.clear();
            contact.path.signedAttachedKg = 0.0;
            if (slot < sc.slotDeferredSteps.size()) {
                sc.slotDeferredSteps[slot] = 0;
                sc.slotCachedWater[slot] = -1.0;
            }
        }
    }
}

} // namespace derivean::tectonics
