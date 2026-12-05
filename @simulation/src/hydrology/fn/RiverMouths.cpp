#include "hydrology/fn/RiversInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "hydrology/constant/Fluvial.hpp"
#include "mantle/constant/Mantle.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::hydrology::detail {

// River-fed hyperpycnal turbidity currents plunge and incise submarine canyons
// when suspended sediment concentration overcomes the freshwater-to-seawater density
// deficit (~26-27 kg/m³ at modern salinity; Mulder & Syvitski 1995; Mulder et al. 2003;
// Parker et al. 1986; Meiburg & Kneller 2010; Harris & Whiteway 2011, credits/coasts.md).
// Hypopycnal plumes settle passively on coastal deltas and shelves.
void routeMarineMouths(HydrologyContext& ctx, RiverWorkspace& ws, double dtYears,
                       std::span<tectonics::SurfaceExchange> exchange, double& releasedWater) {
    const grid::IcoGrid& grid = ctx.grid;
    constexpr double BottomDragCoeff = 0.004;             // Parker et al. (1986) C_D
    constexpr double MaxTurbidityRunoutM = 1'500'000.0;   // 1500 km submarine fan runout (Pirmez & Imran 2003)
    constexpr double ShieldsCritical = 0.045;             // Shields (1936) critical dimensionless bed shear
    constexpr double TurbiditeSiltDiameterM = 25.0e-6;    // Wentworth (1922) fine-medium silt (Pirmez & Imran 2003)
    const double kOmegaRock = unifiedStreamPowerEfficiency();
    const double seawaterDeficitKgM3 = std::max(1.0, 0.76 * std::max(0.0, ctx.ocean.salinity));
    const auto depositMarine = [&](size_t cell, const SedimentLoad& dep) {
        const double f = dep.totalFelsic(), b = dep.totalBasalt();
        if (f <= 0.0 && b <= 0.0) return;
        const double priorF = ctx.crust.sediment[cell], priorB = ctx.crust.basaltSediment[cell];
        ctx.crust.sediment[cell] = priorF + f;
        ctx.crust.basaltSediment[cell] = priorB + b;
        recordSurfaceGrainDeposit(ctx, cell, priorF, priorB, dep);
        if (!exchange.empty()) {
            exchange[cell].depositedM3[0] += ctx.crust.sediment[cell] - priorF;
            exchange[cell].depositedM3[1] += ctx.crust.basaltSediment[cell] - priorB;
        }
        ws.depositedLoad[cell] += dep;
        ctx.deposited += tectonics::sedimentVolume(f, b);
    };
    std::sort(ws.activeMouths.begin(), ws.activeMouths.end());
    for (uint32_t mouthIdx : ws.activeMouths) {
        const size_t mouth = size_t(mouthIdx);
        const SedimentLoad totalLoad = ws.marineMouthLoad[mouth];
        const double totalF = totalLoad.totalFelsic(), totalB = totalLoad.totalBasalt();
        const double carriedVol = totalF + totalB;
        if (carriedVol <= 0.0) continue;
        const double sedMassKg = totalF * petrology::FelsicDensity + totalB * petrology::BasaltDensity;
        const double sedDensity = sedMassKg / carriedVol;
        // Cap turbulent turbidity suspension concentration at Bagnold's ~9% volume auto-suspension
        // limit (~250 kg/m³; Bagnold 1962; Mulder & Alexander 2001; Parker et al. 1986, credits/coasts.md).
        constexpr double MaxTurbidityConcKgM3 = 250.0;
        const double meanConcKgM3 = (dtYears > 0.0 && ws.marineMouthQ[mouth] > 0.0)
            ? (sedMassKg / dtYears) / ws.marineMouthQ[mouth] : 0.0;
        const double buoyancyFactor = std::max(0.0, 1.0 - physics::LiquidEquivalentDensity / sedDensity);
        const double critConcKgM3 = buoyancyFactor > 0.0 ? (seawaterDeficitKgM3 / buoyancyFactor) : MaxTurbidityConcKgM3;
        // Log-normal daily suspended-sediment concentration distribution (Ferguson 1986 Table 1
        // s ≈ 0.75; Mulder & Syvitski 1995; Syvitski et al. 2000, credits/coasts.md).
        constexpr double DailyConcLogSigma = 0.75;
        constexpr double HalfSigmaSq = 0.5 * DailyConcLogSigma * DailyConcLogSigma;
        const double invSqrt2Sigma = 1.0 / (std::numbers::sqrt2 * DailyConcLogSigma);
        double hyperTimeDuty = 0.0;
        double hyperShare = 0.0;
        double excessDensity = 0.0;
        if (meanConcKgM3 > 0.0 && buoyancyFactor > 0.0 && critConcKgM3 < MaxTurbidityConcKgM3) {
            const double logRatio = core::exact::log(critConcKgM3 / meanConcKgM3);
            hyperTimeDuty = 0.5 * core::exact::erfc((logRatio + HalfSigmaSq) * invSqrt2Sigma);
            hyperShare = std::clamp(0.5 * core::exact::erfc((logRatio - HalfSigmaSq) * invSqrt2Sigma), 0.0, 1.0);
            if (hyperShare > 0.0) {
                const double condConc = hyperTimeDuty > 0.0
                    ? meanConcKgM3 * (hyperShare / hyperTimeDuty) : MaxTurbidityConcKgM3;
                const double floodConcKgM3 = std::clamp(condConc, critConcKgM3, MaxTurbidityConcKgM3);
                excessDensity = std::max(0.0, floodConcKgM3 * buoyancyFactor - seawaterDeficitKgM3);
            }
        }
        SedimentLoad carried = scaleLoad(totalLoad, hyperShare);
        SedimentLoad hypo = subtractLoad(totalLoad, carried);
        // Run hyperpycnal turbidity currents BEFORE hypopycnal delta placement and scale canyon
        // incision duration by the flood-exceedance time duty (dtYears * hyperTimeDuty).
        if (carried.total() > 0.0 && excessDensity > 0.0) {
            const double qS = std::max(1.0, ws.marineMouthQ[mouth] / astronomy::JulianYear);
            const double reducedG = physics::Gravity * (excessDensity / physics::SeawaterDensity);
            // Critical densimetric Froude plunge depth Fr_d = U / sqrt(g' H) = 1 (Akiyama & Stefan 1984; Parker et al. 1986).
            const double mouthWidthM = std::max(1.0, FluvialChannelWidthCoeff * std::sqrt(qS));
            const double plungeArg = qS / (mouthWidthM * std::sqrt(reducedG));
            const double currentDepthM = core::approx::cbrt(plungeArg * plungeArg);
            const double wAutoMs = fergusonChurchSettlingMs(TurbiditeSiltDiameterM, sedDensity, physics::SeawaterDensity);
            std::array<double, GrainClassCount> wsClassMs{};
            for (size_t c = 0; c < GrainClassCount; ++c)
                wsClassMs[c] = fergusonChurchSettlingMs(GrainClassDiameterM[c], sedDensity, physics::SeawaterDensity);
            const double tauCritPa = ShieldsCritical * std::max(0.0, sedDensity - physics::SeawaterDensity) * physics::Gravity * TurbiditeSiltDiameterM;
            const double hyperDtYears = dtYears * hyperTimeDuty;
            double runoutM = 0.0;
            size_t cur = mouth;
            for (int guard = 0; guard < 64; ++guard) {
                const double curElev = ctx.topography.elevation[cur];
                const double curSea = ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, cur);
                int32_t steepest = -1;
                double bestSlope = 0.0, bestDrop = 0.0, bestReach = 0.0;
                if (curSea > curElev) {
                    const uint8_t deg = grid.degree[cur];
                    for (uint8_t k = 0; k < deg; ++k) {
                        const int32_t nb = grid.neighbors[cur][k];
                        if (ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, size_t(nb)) <= ctx.topography.elevation[size_t(nb)]) continue;
                        const double drop = curElev - double(ctx.topography.elevation[size_t(nb)]);
                        if (drop <= 0.0) continue;
                        const double reach = grid.edges[size_t(grid.cellEdges[cur][k])].distance;
                        const double slope = drop / std::max(reach, 1.0);
                        if (slope > bestSlope || (slope == bestSlope && (steepest < 0 || nb < steepest))) {
                            bestSlope = slope;
                            bestDrop = drop;
                            bestReach = reach;
                            steepest = nb;
                        }
                    }
                }
                if (steepest < 0 || runoutM >= MaxTurbidityRunoutM || guard == 63) {
                    depositMarine(cur, carried);
                    break;
                }
                // Parker et al. (1986) equilibrium turbidity current velocity and Bagnold (1962) auto-suspension.
                const double speedMs = std::sqrt(reducedG * currentDepthM * bestSlope / BottomDragCoeff);
                const double tauBedPa = physics::SeawaterDensity * reducedG * currentDepthM * bestSlope;
                const bool autoSuspended = (wAutoMs > 0.0) && (speedMs * bestSlope > wAutoMs);
                if (autoSuspended && tauBedPa > tauCritPa && hyperDtYears > 0.0
                    && (ctx.crust.magmaShare.empty() || ctx.crust.magmaShare[cur] < float(mantle::CriticalMeltFraction))) {
                    const double area = grid.area[cur];
                    const double excessPowerWm2 = (tauBedPa - tauCritPa) * speedMs;
                    const double rockRateMYr = kOmegaRock * excessPowerWm2;
                    const double mudRateMYr = MarineMudOverRockErodibility * rockRateMYr;
                    const double wantedMud = area * bestDrop
                        * -core::approx::expm1(-mudRateMYr * hyperDtYears / std::max(bestDrop, 1.0));
                    if (wantedMud > 0.0) {
                        const double priorRes = ctx.crust.alteredCrust.empty()
                            ? 0.0 : ctx.crust.alteredCrust[cur].residue + ctx.crust.alteredCrust[cur].granulite;
                        const auto priorStocks = std::array{ctx.crust.felsic[cur], ctx.crust.basalt[cur] + priorRes,
                                                            ctx.crust.sediment[cur], ctx.crust.basaltSediment[cur]};
                        const auto felsicCoverShares = coverGrainSharesAt(ctx, cur, false);
                        const auto basaltCoverShares = coverGrainSharesAt(ctx, cur, true);
                        const auto coverCut = tectonics::cutCover(ctx.crust, cur, wantedMud);
                        const double remFrac = std::clamp((wantedMud - coverCut.volume) / wantedMud, 0.0, 1.0);
                        const double remDrop = std::max(0.0, bestDrop - coverCut.volume / area);
                        const double wantedRock = remDrop > 0.0
                            ? area * remDrop * -core::approx::expm1(-rockRateMYr * (remFrac * hyperDtYears) / remDrop)
                            : 0.0;
                        const auto rockCut = wantedRock > 0.0 ? tectonics::cutBedrock(ctx.crust, ctx.grid.area, cur, wantedRock) : tectonics::SurfaceCut{};
                        if (!exchange.empty()) {
                            const double afterRes = ctx.crust.alteredCrust.empty()
                                ? 0.0 : ctx.crust.alteredCrust[cur].residue + ctx.crust.alteredCrust[cur].granulite;
                            const auto afterStocks = std::array{ctx.crust.felsic[cur], ctx.crust.basalt[cur] + afterRes,
                                                                ctx.crust.sediment[cur], ctx.crust.basaltSediment[cur]};
                            for (size_t part = 0; part < 4; ++part)
                                exchange[cur].removedM3[part] += priorStocks[part] - afterStocks[part];
                        }
                        addPartitionedGrain(carried.felsic, coverCut.felsic, felsicCoverShares);
                        addPartitionedGrain(carried.basalt, coverCut.basalt, basaltCoverShares);
                        addPartitionedGrain(carried.felsic, rockCut.felsic, FelsicBedrockGrainShare);
                        addPartitionedGrain(carried.basalt, rockCut.basalt, BasaltBedrockGrainShare);
                        releasedWater += rockCut.water;
                        ocean::placeSurfaceWater(ctx.ocean, ctx.hydrology.freshwaterCellM3, ctx.hydrology.freshwaterVolume, cur, rockCut.water);
                        ctx.eroded += coverCut.volume + rockCut.volume;
                    }
                }
                // Advective Rouse settling length L_{s,c} = U * H / w_s(D_c) per grain class
                // (Ferguson & Church 2004 Eq. 4; Meiburg & Kneller 2010; credits/coasts.md).
                SedimentLoad dep{};
                for (size_t c = 0; c < GrainClassCount; ++c) {
                    const double settleLenM = wsClassMs[c] > 0.0
                        ? std::max(1.0, speedMs * currentDepthM / wsClassMs[c]) : MaxTurbidityRunoutM;
                    const double share = -core::approx::expm1(-std::max(bestReach, 1.0) / settleLenM);
                    dep.felsic[c] = carried.felsic[c] * share;
                    dep.basalt[c] = carried.basalt[c] * share;
                    carried.felsic[c] -= dep.felsic[c];
                    carried.basalt[c] -= dep.basalt[c];
                }
                depositMarine(cur, dep);
                runoutM += bestReach;
                cur = size_t(steepest);
            }
        }
        if (hypo.total() > 0.0) {
            // Hypopycnal plume: buoyant river water settles coarsest grains first at the mouth
            // up to true submarine accommodation space and progrades finer grains seaward.
            constexpr double MaxDeltaProgradeM = 1'200'000.0;
            size_t cur = mouth;
            double progradeM = 0.0;
            for (int guard = 0; guard < 32 && hypo.total() > 0.0; ++guard) {
                const double depthM = std::max(0.0, ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, cur) - double(ctx.topography.elevation[cur]));
                int32_t nextSea = -1;
                double nextDist = grid.meanSpacing;
                double deepestElev = double(ctx.topography.elevation[cur]);
                const uint8_t deg = grid.degree[cur];
                for (uint8_t k = 0; k < deg; ++k) {
                    const int32_t nb = grid.neighbors[cur][k];
                    if (ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, size_t(nb)) <= ctx.topography.elevation[size_t(nb)]) continue;
                    const double nbElev = double(ctx.topography.elevation[size_t(nb)]);
                    if (nbElev < deepestElev || (nbElev == deepestElev && (nextSea < 0 || nb < nextSea))) {
                        deepestElev = nbElev;
                        nextSea = nb;
                        nextDist = grid.edges[size_t(grid.cellEdges[cur][k])].distance;
                    }
                }
                const bool canPrograde = nextSea >= 0 && (progradeM + nextDist) <= MaxDeltaProgradeM && guard < 31;
                const SedimentLoad dep = canPrograde
                    ? capDepositCoarseFirst(hypo, grid.area[cur] * depthM, [](double f, double b) {
                          return tectonics::sedimentVolume(f, b);
                      })
                    : hypo;
                depositMarine(cur, dep);
                hypo = subtractLoad(hypo, dep);
                if (!canPrograde) break;
                progradeM += nextDist;
                cur = size_t(nextSea);
            }
        }
    }
}

} // namespace derivean::hydrology::detail
