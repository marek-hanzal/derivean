#include "tectonics/fn/CrustInternal.hpp"

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/FelsicChannelProfile.hpp"
#include "petrology/fn/FelsicCreep.hpp"
#include "physics/constant/Earth.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::tectonics {

void stepCrustChannelFlow(const CrustExchangeInput& in, double /*dtYears*/, double seconds, double radScale,
                          core::Workers* workers) {
    // Non-Newtonian lower-crustal ductile lateral channel flow (Wen et al. 2021 n=4.2, Q=260 kJ/mol;
    // Jones & Maclennan 2005 variable-viscosity channel profile; Beaumont et al. 2004 §9 exact
    // pressure-relaxation ODE; Jaupart & Mareschal 2015 radiogenic self-heating, credits/planet.md).
    const grid::IcoGrid& grid = in.grid;
    const int n = grid.cells;
    constexpr double AiryShare = 1.0 - petrology::FelsicDensity / petrology::AsthenosphereDensity;
    constexpr double BuoyancyFactor = petrology::FelsicDensity * physics::Gravity * AiryShare;
    constexpr int FlowSubsteps = 2;
    const double subSeconds = seconds / double(FlowSubsteps);
    const bool hasMagma = !in.crust.magmaticCrust.empty();
    const bool hasMantleTemp = !in.mantleTemp.empty();
    struct CellChannel {
        double solidM{};
        double mobilityK{};
        double sweptShare{};
    };
    struct FlowEdge {
        std::size_t donor{};
        std::size_t recv{};
        double proposed{};
    };
    struct ChannelWorkspace {
        std::vector<CellChannel> cells;
        std::vector<std::vector<FlowEdge>> blockEdges;
        std::vector<double> proposedOut;
        std::vector<double> deltaFelsic;
    };
    static thread_local ChannelWorkspace tlsCh;
    auto& ch = tlsCh;
    ch.cells.resize(std::size_t(n));
    const int edgeCount = int(grid.edges.size());
    const int edgeBlockSize = edgeCount <= 16384 ? 512 : 1024;
    const int edgeBlocks = (edgeCount + edgeBlockSize - 1) / edgeBlockSize;
    if (int(ch.blockEdges.size()) < edgeBlocks) ch.blockEdges.resize(std::size_t(edgeBlocks));
    for (int sub = 0; sub < FlowSubsteps; ++sub) {
        const auto evalCells = [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const std::size_t idx = std::size_t(i);
                const double area = grid.area[idx];
                const double hf = in.crust.felsic[idx] / area;
                if (!(hf > 0.0)) {
                    ch.cells[idx] = {};
                    continue;
                }
                const double lid = lithosphereDepthAt(in.lid, in.lithosphereM, idx);
                const double lavaM = hasMagma ? (in.crust.magmaticCrust[idx].lava.volume / area) : 0.0;
                const double coverM = sedimentVolume(in.crust, idx) / area + lavaM;
                const double solidM = std::min(hf, std::max(0.0, lid - coverM));
                if (!(solidM > 0.0)) {
                    ch.cells[idx] = {};
                    continue;
                }
                const double mTemp = hasMantleTemp ? double(in.mantleTemp[idx]) : 0.0;
                const double ambientK = in.mantlePotentialKelvin + mTemp;
                const double surfaceK = in.surfaceKelvin + in.surfaceThermalResponse * mTemp;
                const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(surfaceK, ambientK));
                const double craton = cratonShareAt(in.crust, idx);
                const double cellRadProd = crustalRadiogenicProductionWm3(radScale, craton);
                const double totalFelsicColM = coverM + solidM;
                const double zQuartz = crustalIsothermDepthM(
                    WetQuartzDuctileK, lid, totalFelsicColM, surfaceK, lidBaseK, cellRadProd);
                if (!(zQuartz < totalFelsicColM)) {
                    ch.cells[idx] = {solidM, 0.0, 0.0};
                    continue;
                }
                const double topK = conductiveGeothermAt(coverM, lid, totalFelsicColM, surfaceK, lidBaseK, cellRadProd);
                const double midK = conductiveGeothermAt(coverM + 0.5 * solidM, lid, totalFelsicColM, surfaceK, lidBaseK, cellRadProd);
                const double botK = conductiveGeothermAt(totalFelsicColM, lid, totalFelsicColM, surfaceK, lidBaseK, cellRadProd);
                const petrology::FelsicChannelProfile prof = petrology::felsicChannelProfile(topK, botK, midK);
                ch.cells[idx] = {solidM, prof.mobilityKelvin, prof.sweptShare};
            }
        };
        if (workers && n >= 1024) workers->parallelFor(n, evalCells, 256);
        else evalCells(0, n);
        bool anyMobile = false;
        for (int i = 0; i < n; ++i) {
            if (ch.cells[std::size_t(i)].mobilityK > 0.0 && ch.cells[std::size_t(i)].sweptShare > 0.0) {
                anyMobile = true;
                break;
            }
        }
        if (!anyMobile) break;

        const auto evalEdgeBlocks = [&](int bBegin, int bEnd) {
            for (int b = bBegin; b < bEnd; ++b) {
                auto& out = ch.blockEdges[std::size_t(b)];
                out.clear();
                const int first = b * edgeBlockSize;
                const int last = std::min(first + edgeBlockSize, edgeCount);
                for (int e = first; e < last; ++e) {
                    const auto& edge = grid.edges[std::size_t(e)];
                    const std::size_t a = std::size_t(edge.left), bIdx = std::size_t(edge.right);
                    const auto& ca = ch.cells[a];
                    const auto& cb = ch.cells[bIdx];
                    if (ca.mobilityK <= 0.0 || cb.mobilityK <= 0.0) continue;
                    const double ha = in.crust.felsic[a] / grid.area[a];
                    const double hb = in.crust.felsic[bIdx] / grid.area[bIdx];
                    if (ha == hb) continue;
                    const double thickness = std::min(ca.solidM, cb.solidM);
                    if (!(thickness > 0.0)) continue;
                    const double headPa = BuoyancyFactor * (ha - hb);
                    const double pressureDropPaPerM3 = BuoyancyFactor * (1.0 / grid.area[a] + 1.0 / grid.area[bIdx]);
                    const double reliefM = AiryShare * (ha - hb);
                    const double pathM = std::sqrt(edge.distance * edge.distance + reliefM * reliefM);
                    const double normalThicknessM = thickness * (edge.distance / pathM);
                    const double request = petrology::advanceFelsicFaceM3(headPa, pressureDropPaPerM3,
                                                                          edge.length, pathM, normalThicknessM,
                                                                          ca.mobilityK, cb.mobilityK, subSeconds);
                    if (request == 0.0) continue;
                    const bool leftToRight = request > 0.0;
                    const std::size_t donor = leftToRight ? a : bIdx;
                    const std::size_t recv = leftToRight ? bIdx : a;
                    const double sweptCap = grid.area[donor] * thickness * ch.cells[donor].sweptShare;
                    const double proposed = std::min(std::abs(request), std::min(sweptCap, in.crust.felsic[donor]));
                    if (proposed > 0.0) out.push_back({donor, recv, proposed});
                }
            }
        };
        if (workers && edgeBlocks > 1 && edgeCount >= 4096) workers->parallelFor(edgeBlocks, evalEdgeBlocks);
        else evalEdgeBlocks(0, edgeBlocks);

        bool anyFlow = false;
        ch.proposedOut.assign(std::size_t(n), 0.0);
        for (int b = 0; b < edgeBlocks; ++b) {
            for (const auto& fe : ch.blockEdges[std::size_t(b)]) {
                ch.proposedOut[fe.donor] += fe.proposed;
                anyFlow = true;
            }
        }
        if (!anyFlow) break;
        ch.deltaFelsic.assign(std::size_t(n), 0.0);
        for (int b = 0; b < edgeBlocks; ++b) {
            for (const auto& fe : ch.blockEdges[std::size_t(b)]) {
                const double maxDonorOut = std::min(
                    in.crust.felsic[fe.donor],
                    0.5 * grid.area[fe.donor] * ch.cells[fe.donor].solidM * ch.cells[fe.donor].sweptShare);
                const double scale = ch.proposedOut[fe.donor] > maxDonorOut && ch.proposedOut[fe.donor] > 0.0
                    ? maxDonorOut / ch.proposedOut[fe.donor] : 1.0;
                const double transfer = fe.proposed * scale;
                ch.deltaFelsic[fe.donor] -= transfer;
                ch.deltaFelsic[fe.recv] += transfer;
            }
        }
        for (int i = 0; i < n; ++i) in.crust.felsic[std::size_t(i)] += ch.deltaFelsic[std::size_t(i)];
    }
}

} // namespace derivean::tectonics
