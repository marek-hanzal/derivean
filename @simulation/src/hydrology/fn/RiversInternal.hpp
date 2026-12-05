#pragma once

#include "hydrology/fn/FluvialGrainLoad.hpp"
#include "hydrology/fn/Lake.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "petrology/type/Basement.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace derivean::hydrology::detail {

struct RiverNetwork {
    std::vector<int32_t> downstream, downstreamEdge, order, lakeOutlet, lakeWetMembers;
    std::vector<uint32_t> lakeMemberBegin, lakeMemberEnd;
    std::vector<double> discharge;
    std::vector<double> lakeVolumeM3;
    bool rains{};
};

struct RiverWorkspace {
    RiverNetwork flow;
    std::vector<double> carried, filled, own, evaporation, marineHead, iceFlux, strataCutOffsetM;
    std::vector<std::pair<double, int32_t>> heap;
    std::vector<uint8_t> visited, lakeVisited;
    std::vector<int32_t> lakeOf, pondOf, prevDownstream, lakeBfsQueue;
    std::vector<LakeBasin> lakes;
    std::vector<SedimentLoad> load, marineMouthLoad, sinkRingSpill, hillDep, depositedLoad, transportedLoad;
    std::vector<double> marineMouthQ, prevMouthQ;
    std::vector<uint32_t> dirtySpillCells, activeMouths;
};

struct RouteContext {
    double priorFresh{};
    double fundingExposedEvap{};
    double marineTransferM3{};
    int32_t dryOutlet{-1};
    bool hasMarineStock{};
    bool storing{};
};

using HeapEntry = std::pair<double, int32_t>;

// 4-ary min-heap with identical (height, cell) total order as std::push_heap/pop_heap
// (halves tree depth and cache misses while preserving bit-identical pop sequence).
inline void heap4Push(std::vector<HeapEntry>& heap, HeapEntry item) {
    size_t i = heap.size();
    heap.push_back(item);
    while (i > 0) {
        const size_t p = (i - 1) >> 2;
        if (!(item < heap[p])) break;
        heap[i] = heap[p];
        i = p;
    }
    heap[i] = item;
}

inline HeapEntry heap4Pop(std::vector<HeapEntry>& heap) {
    const HeapEntry top = heap[0];
    const HeapEntry last = heap.back();
    heap.pop_back();
    const size_t sz = heap.size();
    if (sz > 0) {
        size_t i = 0;
        for (;;) {
            const size_t c0 = (i << 2) + 1;
            if (c0 >= sz) break;
            size_t best = c0;
            const size_t cEnd = std::min(sz, c0 + 4);
            for (size_t c = c0 + 1; c < cEnd; ++c)
                if (heap[c] < heap[best]) best = c;
            if (!(heap[best] < last)) break;
            heap[i] = heap[best];
            i = best;
        }
        heap[i] = last;
    }
    return top;
}

inline void heap4Build(std::vector<HeapEntry>& heap) {
    const size_t sz = heap.size();
    if (sz <= 1) return;
    for (size_t start = ((sz - 2) >> 2) + 1; start-- > 0;) {
        const HeapEntry item = heap[start];
        size_t i = start;
        for (;;) {
            const size_t c0 = (i << 2) + 1;
            if (c0 >= sz) break;
            size_t best = c0;
            const size_t cEnd = std::min(sz, c0 + 4);
            for (size_t c = c0 + 1; c < cEnd; ++c)
                if (heap[c] < heap[best]) best = c;
            if (!(heap[best] < item)) break;
            heap[i] = heap[best];
            i = best;
        }
        heap[i] = item;
    }
}

// Sklar & Dietrich (2001) Table 1 & Eq. 1 rock abrasion erodibility scaling K ~ sigma_T^(-2)
// relative to reference basaltic bedrock (sigma_T = 9.0 MPa; credits/landscape.md).
inline constexpr double BasaltTensileMpa = 9.0;
inline constexpr double SedimentCoverTensileMpa = 5.5;
inline constexpr double MarineMudTensileMpa = 2.0;

inline constexpr double CoverRelativeErodibility =
    (BasaltTensileMpa / SedimentCoverTensileMpa) * (BasaltTensileMpa / SedimentCoverTensileMpa);
inline constexpr double MarineMudOverRockErodibility =
    (BasaltTensileMpa / MarineMudTensileMpa) * (BasaltTensileMpa / MarineMudTensileMpa);

RiverWorkspace& riverWorkspace();
RiverNetwork& routeWater(HydrologyContext& ctx, double dtYears, bool settling = false,
                         RiverFunding* riverFunding = nullptr);
void reconcileZeroDtHydrology(HydrologyContext& ctx, const RiverWorkspace& ws, const RiverNetwork& flow);
void accumulateNetworkFlow(HydrologyContext& ctx, RiverWorkspace& ws, const RouteContext& route,
                           double dtYears, bool settling, RiverFunding* riverFunding);

double riverChannelWidthM(double dischargeM3Yr, double maxWidthM);
double fergusonChurchSettlingMs(double grainDiameterM, double grainDensityKgM3, double fluidDensityKgM3);
double rockErodibilityRelative(petrology::Basement basement);
double rockErodibilityRelative(petrology::Basement basement, double felsicShare, double cratonKeel);
double streamPowerRateMYr(double dischargeM3Yr, double maxWidthM);
double unifiedStreamPowerEfficiency();
double rouseConcentrationRatio(double rouseNumber);
double channelClassSettlingMYr(double grainDiameterM, double grainDensityKgM3,
                               double dischargeM3Yr, double widthM, double slope);
double channelEffectiveSettlingMYr(double dischargeM3Yr, double widthM, double slope);
void channelGrainPassages(double dischargeM3Yr, double widthM, double reach, double slope,
                          std::array<SedimentPassage, GrainClassCount>& felsicOut,
                          std::array<SedimentPassage, GrainClassCount>& basaltOut);

EntrainedLoad entrainRiverBed(HydrologyContext& ctx, size_t cell, double drop, double reach,
                              double discharge, double incomingDepositDepthM, double dtYears,
                              tectonics::SurfaceExchange* exchange, RiverWorkspace* ws = nullptr);
void routeFluvialCell(HydrologyContext& ctx, RiverWorkspace& ws, size_t i, int32_t below,
                      double dtYears, const SedimentLoad& incoming, tectonics::SurfaceExchange* transfers,
                      EntrainedLoad& entrained, SedimentLoad& outgoing, double& releasedWater);

double snowSublimationMYr(double kelvin);
void routeGlacialCell(HydrologyContext& ctx, RiverWorkspace& ws, size_t i, int32_t below,
                      double dtYears, const SedimentLoad& incoming, tectonics::SurfaceExchange* transfers,
                      EntrainedLoad& entrained, SedimentLoad& outgoing, double& releasedWater);

std::array<double, GrainClassCount> coverGrainSharesAt(const HydrologyContext& ctx, size_t cell, bool basalt);
tectonics::SurfaceCut cutCoverForHydrology(HydrologyContext& ctx, RiverWorkspace* ws, size_t cell,
                                           double volume, SedimentLoad& outCoverLoad,
                                           const std::array<double, GrainClassCount>* overrideShares = nullptr);
void recordSurfaceGrainDeposit(HydrologyContext& ctx, size_t cell, double priorFelsic, double priorBasalt,
                               const SedimentLoad& dep);
void depositRiverLoad(HydrologyContext& ctx, RiverWorkspace& ws, size_t i, int32_t below,
                      const SedimentLoad& laid, std::span<tectonics::SurfaceExchange> exchange);
double registerOpenLakeMembers(const HydrologyContext& ctx, RiverWorkspace& ws,
                               int32_t outlet, int32_t lakeIndex, int32_t below,
                               double overflow, bool settling);
bool depositOpenLakeLoad(HydrologyContext& ctx, RiverWorkspace& ws, size_t outlet,
                         const SedimentLoad& laid, std::span<tectonics::SurfaceExchange> exchange);
void flushSinkRingSpill(HydrologyContext& ctx, RiverWorkspace& ws, std::span<tectonics::SurfaceExchange> exchange);
void erodeHillslopes(HydrologyContext& ctx, RiverWorkspace& ws, std::span<const double> preCover,
                     double dtYears, std::span<tectonics::SurfaceExchange> exchange, double& releasedWater);

void routeMarineMouths(HydrologyContext& ctx, RiverWorkspace& ws, double dtYears,
                       std::span<tectonics::SurfaceExchange> exchange, double& releasedWater);

} // namespace derivean::hydrology::detail
