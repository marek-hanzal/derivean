#include "hydrology/fn/RiversInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "hydrology/constant/Fluvial.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Water.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <array>

namespace derivean::hydrology::detail {

EntrainedLoad entrainRiverBed(HydrologyContext& ctx, size_t cell, double drop, double reach,
                              double discharge, double incomingDepositDepthM, double dtYears,
                              tectonics::SurfaceExchange* exchange) {
    const double area = ctx.grid.area[cell];
    const double cover = tectonics::sedimentVolume(ctx.crust, cell);
    const double coverSolid = ctx.crust.sediment[cell] + ctx.crust.basaltSediment[cell];
    const double coverExpansion = coverSolid > 0.0 ? cover / coverSolid : 1.0;
    const petrology::Basement basement = ctx.crust.basement.empty() ? petrology::Basement::Oceanic : ctx.crust.basement[cell];
    const double rockTotal = ctx.crust.felsic[cell] + ctx.crust.basalt[cell];
    const double felsicShare = rockTotal > 0.0 ? std::clamp(ctx.crust.felsic[cell] / rockTotal, 0.0, 1.0) : 0.0;
    const double cratonKeel = ctx.crust.cratonKeel.size() == size_t(ctx.grid.cells)
        ? std::clamp(double(ctx.crust.cratonKeel[cell]), 0.0, 1.0)
        : (basement == petrology::Basement::Craton ? 1.0 : 0.0);
    const double rockK = rockErodibilityRelative(basement, felsicShare, cratonKeel);
    // SPACE (Shobe et al. 2017, Eqs. 7–8; Sklar & Dietrich 2001, 2004): existing plus equilibrium
    // active alluvial cover shelters bedrock and supplies weaker unconsolidated solids.
    const double effectiveCoverM = cover / area + 0.5 * std::max(0.0, incomingDepositDepthM);
    const double exposure = core::approx::exp(-effectiveCoverM / FluvialCoverShieldingM);
    const double rockWeight = rockK * exposure;
    const double coverWeight = CoverRelativeErodibility * (1.0 - exposure) * coverExpansion;
    const double weight = rockWeight + coverWeight;
    // Exact Airy-rebounded surface-lowering fraction f_iso = 1 - rho / AsthenosphereDensity
    // (Baldwin et al. 2003): removing 1 m of rock lowers compensated topography by f_iso m.
    const double rockDensity = ctx.crust.felsic[cell] > 0.0 ? petrology::FelsicDensity : petrology::BasaltDensity;
    const double fIsoRock = std::max(0.05, 1.0 - rockDensity / petrology::AsthenosphereDensity);
    const double fIsoCover = std::max(0.05, 1.0 - petrology::SedimentDensity / petrology::AsthenosphereDensity);
    const double rockShare = weight > 0.0 ? rockWeight / weight : 1.0;
    const double fIso = rockShare * fIsoRock + (1.0 - rockShare) * fIsoCover;
    const double powerMYr = streamPowerRateMYr(discharge, area / std::max(reach, 1.0));
    const double deltaZ = drop * -core::approx::expm1(-fIso * weight * powerMYr * dtYears / std::max(reach, 1.0));
    // Bound explicit per-step rock cut to <= 2.0 * drop so Airy-rebounded incision stays
    // monotonic without overshooting downstream accommodation space in a single multi-Myr step.
    const double removed = area * std::min(deltaZ / fIso, 2.0 * drop);
    const auto stocks = [&] {
        const double res = ctx.crust.alteredCrust.empty()
            ? 0.0 : ctx.crust.alteredCrust[cell].residue + ctx.crust.alteredCrust[cell].granulite;
        return std::array{ctx.crust.felsic[cell], ctx.crust.basalt[cell] + res,
                          ctx.crust.sediment[cell], ctx.crust.basaltSediment[cell]};
    };
    const auto prior = exchange ? stocks() : std::array<double, 4>{};
    const double coverRequest = weight > 0.0 ? removed * (coverWeight / weight) : 0.0;
    const double rockRequest = weight > 0.0 ? removed * (rockWeight / weight) : 0.0;
    const auto felsicCoverShares = coverGrainSharesAt(ctx, cell, false);
    const auto basaltCoverShares = coverGrainSharesAt(ctx, cell, true);
    const auto coverCut = tectonics::cutCover(ctx.crust, cell, coverRequest);
    auto rockCut = tectonics::cutBedrock(ctx.crust, ctx.grid.area, cell, rockRequest);
    // If thin alluvial cover strips mid-step, reallocate only the newly gained bedrock
    // exposure over the remaining step fraction (never double-counting rockCut).
    if (cover > 0.0 && coverRequest > coverCut.volume && coverCut.volume >= 0.999999 * cover) {
        const double remFrac = std::clamp((coverRequest - coverCut.volume) / coverRequest, 0.0, 1.0);
        const double remDrop = std::max(0.0, drop - (coverCut.volume * fIsoCover + rockCut.volume * fIsoRock) / area);
        const double postExposure = core::approx::exp(-0.5 * std::max(0.0, incomingDepositDepthM) / FluvialCoverShieldingM);
        const double gainedExposure = std::max(0.0, postExposure - exposure);
        const double extraDeltaZ = remDrop
            * -core::approx::expm1(-fIsoRock * rockK * gainedExposure * powerMYr * (remFrac * dtYears) / std::max(reach, 1.0));
        const double maxExtraWanted = std::max(0.0, area * 2.0 * drop - (coverCut.volume + rockCut.volume));
        const double extraWanted = std::min(area * (extraDeltaZ / fIsoRock), maxExtraWanted);
        if (extraWanted > 0.0) {
            const auto extraCut = tectonics::cutBedrock(ctx.crust, ctx.grid.area, cell, extraWanted);
            rockCut.felsic += extraCut.felsic;
            rockCut.basalt += extraCut.basalt;
            rockCut.water += extraCut.water;
            rockCut.volume += extraCut.volume;
        }
    }
    if (exchange) {
        const auto after = stocks();
        for (size_t part = 0; part < prior.size(); ++part) exchange->removedM3[part] += prior[part] - after[part];
    }
    EntrainedLoad out{};
    addPartitionedGrain(out.load.felsic, coverCut.felsic, felsicCoverShares);
    addPartitionedGrain(out.load.basalt, coverCut.basalt, basaltCoverShares);
    addPartitionedGrain(out.load.felsic, rockCut.felsic, FelsicBedrockGrainShare);
    addPartitionedGrain(out.load.basalt, rockCut.basalt, BasaltBedrockGrainShare);
    out.water = rockCut.water;
    out.volume = coverCut.volume + rockCut.volume;
    return out;
}

void routeFluvialCell(HydrologyContext& ctx, RiverWorkspace& ws, size_t i, int32_t below,
                      double dtYears, const SedimentLoad& incoming, tectonics::SurfaceExchange* transfers,
                      EntrainedLoad& entrained, SedimentLoad& outgoing, double& releasedWater) {
    const grid::IcoGrid& grid = ctx.grid;
    const auto& flow = ws.flow;
    const size_t j = size_t(below);
    const int32_t edgeIdx = flow.downstreamEdge[i];
    const double reach = edgeIdx >= 0 ? grid.edges[size_t(edgeIdx)].distance : grid.meanSpacing;
    const bool isLake = ctx.hydrology.freshwaterLevel[i] > ctx.topography.elevation[i];
    const bool submerged = std::max(ctx.hydrology.freshwaterLevel[i], ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, i)) > ctx.topography.elevation[i];
    const double base = std::max({double(ctx.topography.elevation[j]), ctx.hydrology.freshwaterLevel[j], ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, j)});
    const double drop = submerged ? 0.0 : std::max(0.0, double(ctx.topography.elevation[i]) - base);
    const double widthM = riverChannelWidthM(flow.discharge[i], grid.area[i] / std::max(reach, 1.0));
    const double slope = drop / std::max(reach, 1.0);
    // Rouse (1937) + Ferguson & Church (2004) Eq. 4 per-class settling speed across Manning
    // shear velocity u_* = sqrt(g h S), weighted by bankfull flood intermittency I_f (Paola et al.
    // 1992; Parker 2004; Davy & Lague 2009 §4.1) so gravel/sand settle upstream while silt/clay
    // travel downstream to coastal plains and oceans.
    std::array<SedimentPassage, GrainClassCount> passF{}, passB{};
    channelGrainPassages(flow.discharge[i], widthM, reach, slope, passF, passB);
    if (drop > 0.0) {
        // Steady-state SPACE active alluvial cover (Shobe et al. 2017, Eqs. 2, 7 & 8):
        // sum per-class incoming deposition flux D = sum_c (1 - P_in,c) (Q_sed,c / dt) / A.
        double incDepF = 0.0, incDepB = 0.0;
        for (size_t c = 0; c < GrainClassCount; ++c) {
            incDepF += (1.0 - passF[c].incoming) * incoming.felsic[c];
            incDepB += (1.0 - passB[c].incoming) * incoming.basalt[c];
        }
        const double depRateMYr = dtYears > 0.0
            ? (tectonics::sedimentVolume(incDepF, incDepB) / dtYears) / grid.area[i] : 0.0;
        const double maxCoverEntrainMYr = CoverRelativeErodibility
            * streamPowerRateMYr(flow.discharge[i], grid.area[i] / std::max(reach, 1.0)) * slope;
        double activeIncomingCoverM = 0.0;
        if (depRateMYr > 0.0) {
            const double loadRatio = maxCoverEntrainMYr > 0.0
                ? std::min(0.99, depRateMYr / maxCoverEntrainMYr) : 0.99;
            activeIncomingCoverM = -FluvialCoverShieldingM * core::exact::log(1.0 - loadRatio);
        }
        entrained = entrainRiverBed(ctx, i, drop, reach, flow.discharge[i], activeIncomingCoverM, dtYears, transfers);
        releasedWater += entrained.water;
        ocean::placeSurfaceWater(ctx.ocean, ctx.hydrology.freshwaterCellM3, ctx.hydrology.freshwaterVolume, i, entrained.water);
        ctx.eroded += entrained.volume;
    }

    if (isLake) {
        // Brune (1953) / Gill (1979) reservoir/lake trap efficiency by grain class: clay passes
        // at Brune fine washload rate while coarser silt/sand/gravel settle exponentially faster
        // by Ferguson & Church (2004) Eq. 4 settling velocity ratio w_s(D_c) / w_s(D_clay).
        static const std::array<double, GrainClassCount> LakeSettleRatio = [] {
            const double wsClay = fergusonChurchSettlingMs(GrainClassDiameterM[GrainClay], petrology::FelsicDensity, physics::LiquidEquivalentDensity);
            std::array<double, GrainClassCount> r{};
            for (size_t c = 0; c < GrainClassCount; ++c)
                r[c] = fergusonChurchSettlingMs(GrainClassDiameterM[c], petrology::FelsicDensity, physics::LiquidEquivalentDensity) / wsClay;
            return r;
        }();
        const double lakeVol = flow.lakeVolumeM3[i] > 0.0
            ? flow.lakeVolumeM3[i]
            : std::max(0.0, ctx.hydrology.freshwaterLevel[i] - double(ctx.topography.elevation[i])) * grid.area[i];
        const double tauYr = lakeVol / flow.discharge[i];
        const double brunePass = (0.012 + 0.02 * tauYr) / (0.012 + 1.02 * tauYr);
        for (size_t c = 0; c < GrainClassCount; ++c) {
            const double classPass = (c == GrainClay)
                ? brunePass
                : brunePass * core::approx::exp(-std::min(50.0, 0.01 * tauYr * LakeSettleRatio[c]));
            outgoing.felsic[c] = classPass * incoming.felsic[c];
            outgoing.basalt[c] = classPass * incoming.basalt[c];
        }
        const SedimentLoad trapped = subtractLoad(incoming, outgoing);
        const SedimentLoad capped = capDepositCoarseFirst(trapped, lakeVol, [](double f, double b) {
            return tectonics::sedimentVolume(f, b);
        });
        outgoing = subtractLoad(incoming, capped);
    } else {
        // Mesh-independent hydraulic channel passage per grain class (clay, silt, sand, gravel).
        const SedimentLoad available = addLoad(incoming, entrained.load);
        for (size_t c = 0; c < GrainClassCount; ++c) {
            outgoing.felsic[c] = passF[c].incoming * incoming.felsic[c] + passF[c].local * entrained.load.felsic[c];
            outgoing.basalt[c] = passB[c].incoming * incoming.basalt[c] + passB[c].local * entrained.load.basalt[c];
        }
        // Bound single-step alluvial aggradation on sloping reaches (retaining coarsest grains
        // first so excess fine sediment bypasses downstream toward coastal plains and shelves).
        const SedimentLoad laid = subtractLoad(available, outgoing);
        const double maxLayVol = grid.area[i] * std::max(1.0, 1.5 * drop);
        const SedimentLoad kept = capDepositCoarseFirst(laid, maxLayVol, [](double f, double b) {
            return tectonics::sedimentVolume(f, b);
        });
        outgoing = subtractLoad(available, kept);
    }
    const bool enteringMarine =
        ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, i) <= ctx.topography.elevation[i]
        && ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, j) > ctx.topography.elevation[j];
    if (enteringMarine) {
        // Always record marine mouth discharge (including clear-water rivers with zero sediment)
        // so RiverCrossingContract never misses clear-water marine outlets.
        ws.marineMouthQ[j] += flow.discharge[i];
        if (outgoing.total() > 0.0) {
            if (ws.marineMouthLoad[j].total() == 0.0)
                ws.activeMouths.push_back(uint32_t(j));
            ws.marineMouthLoad[j] += outgoing;
        }
    } else {
        ws.load[j] += outgoing;
    }
}

} // namespace derivean::hydrology::detail
