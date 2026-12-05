#include "hydrology/fn/RiversInternal.hpp"

#include "core/fn/Approx.hpp"
#include "mantle/constant/Mantle.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::hydrology::detail {

// Mass-conserving nonlinear hillslope creep & regional threshold bedrock landsliding
// (Culling 1960; Fernandes & Dietrich 1997; Schmidt & Montgomery 1995 Eq. 1; Roering et al.
// 1999 Eq. 5; Montgomery & Brandon 2002 §2 & Eq. 5; Avouac & Burov 1996 Table 1,
// credits/landscape.md). Soil creep (K_soil = 0.01 m²/yr) diffuses loose cover at any slope,
// while bare bedrock fails via threshold landsliding (K_ls = 2500 m²/yr) only where relief
// exceeds the Culmann critical cohesive rock-slope height H_c = (4 c / (rho g)) tan(pi/4 + phi/2).
void erodeHillslopes(HydrologyContext& ctx, RiverWorkspace& ws, std::span<const double> preCover,
                     double dtYears, std::span<tectonics::SurfaceExchange> exchange, double& releasedWater) {
    const grid::IcoGrid& grid = ctx.grid;
    const size_t n = size_t(grid.cells);
    constexpr double SoilCreepDiffusivityM2Yr = 0.01;             // Fernandes & Dietrich (1997) Table 1
    constexpr double RegionalLandslideDiffusivityM2Yr = 2'500.0;  // Avouac & Burov (1996) Table 1 mid-range
    constexpr double HillslopeCriticalSlope = 0.60;               // Montgomery & Brandon (2002) tan(31°)
    constexpr double LocalReliefWindowM = 10'000.0;               // Montgomery & Brandon (2002) 10 km window
    constexpr double RockMassCohesionPa = 1.0e6;                  // Schmidt & Montgomery (1995) Table 1
    constexpr double ByerleeMu = 0.60;                            // Byerlee (1978) tan(phi) = 0.60
    const double secPlusTanPhi = std::sqrt(1.0 + ByerleeMu * ByerleeMu) + ByerleeMu;
    constexpr double SupercriticalDenomFloor = SoilCreepDiffusivityM2Yr / RegionalLandslideDiffusivityM2Yr;
    auto& hillDep = ws.hillDep;
    hillDep.assign(n, SedimentLoad{});
    const bool hasCellEdges = grid.cellEdges.size() == n;
    const bool hasMagma = ctx.crust.magmaShare.size() == n;
    const bool hasAltered = !ctx.crust.alteredCrust.empty();
    const bool hasFreshwater = ctx.hydrology.freshwaterLevel.size() == n;
    for (size_t i = 0; i < n; ++i) {
        if (hasMagma && ctx.crust.magmaShare[i] >= float(mantle::CriticalMeltFraction)) continue;
        const double elevI = double(ctx.topography.elevation[i]);
        const double freshI = hasFreshwater ? ctx.hydrology.freshwaterLevel[i] : ocean::DryWaterLevel;
        if (std::max(freshI, ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, i)) > elevI) continue;
        const double availCheck = ctx.crust.felsic[i] + ctx.crust.basalt[i] + preCover[i]
            + (hasAltered ? ctx.crust.alteredCrust[i].residue + ctx.crust.alteredCrust[i].granulite : 0.0);
        if (!(availCheck > 0.0)) continue;
        const uint8_t deg = grid.degree[i];
        if (deg == 0) continue;
        const double rockDensity = ctx.crust.felsic[i] > 0.0 ? petrology::FelsicDensity : petrology::BasaltDensity;
        const double fIso = std::max(0.05, 1.0 - rockDensity / petrology::AsthenosphereDensity);
        const double culmannHeightM = (4.0 * RockMassCohesionPa / (rockDensity * physics::Gravity)) * secPlusTanPhi;
        const double areaI = grid.area[i];
        std::array<double, 6> edgeRate{};
        double sumRate = 0.0, sumRockRate = 0.0, sumLambda = 0.0, maxDrop = 0.0, maxExDrop = 0.0;
        int lastIdx = -1;
        for (uint8_t k = 0; k < deg; ++k) {
            const size_t nb = size_t(grid.neighbors[i][k]);
            const double freshNb = hasFreshwater ? ctx.hydrology.freshwaterLevel[nb] : ocean::DryWaterLevel;
            const double baseNb = std::max({double(ctx.topography.elevation[nb]), freshNb, ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, nb)});
            const double drop = elevI - baseNb;
            if (drop <= 0.0) continue;
            const int32_t eIdx = hasCellEdges ? grid.cellEdges[i][k] : -1;
            const double reach = (eIdx >= 0 && grid.edges[size_t(eIdx)].distance > 0.0)
                ? grid.edges[size_t(eIdx)].distance : grid.meanSpacing;
            if (!(reach > 0.0)) continue;
            const double width = (eIdx >= 0 && grid.edges[size_t(eIdx)].length > 0.0)
                ? grid.edges[size_t(eIdx)].length : (areaI / reach);
            if (!(width > 0.0)) continue;
            const double slope = drop / reach;
            const double exDrop = std::max(0.0, drop - culmannHeightM);
            double dRock = 0.0;
            if (exDrop > 0.0) {
                // Exact Roering et al. (1999) Eq. 5 nonlinear diffusivity D / (1 - (S / S_c)^2).
                const double localSlope = exDrop / std::min(reach, LocalReliefWindowM);
                const double ratio = localSlope / HillslopeCriticalSlope;
                const double denom = std::max(SupercriticalDenomFloor, 1.0 - ratio * ratio);
                dRock = RegionalLandslideDiffusivityM2Yr / denom;
            }
            const double dCover = preCover[i] > 0.0 ? SoilCreepDiffusivityM2Yr : 0.0;
            const double coverFlux = width * dCover * slope;
            const double rockFlux = width * dRock * (exDrop / reach);
            const double rate = coverFlux + rockFlux;
            if (!(rate > 0.0)) continue;
            edgeRate[k] = rate;
            sumRate += rate;
            sumRockRate += rockFlux;
            sumLambda += fIso * width * (dCover + dRock) * (1.0 / reach) * (1.0 / areaI + 1.0 / grid.area[nb]);
            maxDrop = std::max(maxDrop, drop);
            maxExDrop = std::max(maxExDrop, exDrop);
            lastIdx = int(k);
        }
        if (!(sumRate > 0.0) || lastIdx < 0) continue;
        const double lambdaDt = sumLambda * dtYears;
        const double damp = lambdaDt > 1.0e-9 ? (-core::approx::expm1(-lambdaDt)) / lambdaDt : 1.0;
        const double eqCap = areaI * std::min(0.45 * std::max(maxExDrop, preCover[i] > 0.0 ? maxDrop : 0.0) / fIso,
                                              1.5 * maxDrop);
        const double cutRequest = std::min(sumRate * dtYears * damp, eqCap);
        if (!(cutRequest > 0.0)) continue;
        const double maxRockRequest = cutRequest * (sumRockRate / sumRate);
        const auto stocks = [&] {
            const double res = hasAltered
                ? ctx.crust.alteredCrust[i].residue + ctx.crust.alteredCrust[i].granulite : 0.0;
            return std::array{ctx.crust.felsic[i], ctx.crust.basalt[i] + res,
                              ctx.crust.sediment[i], ctx.crust.basaltSediment[i]};
        };
        const auto prior = !exchange.empty() ? stocks() : std::array<double, 4>{};
        const auto felsicCoverShares = preCover[i] > 0.0 ? coverGrainSharesAt(ctx, i, false) : FelsicCoverGrainShare;
        const auto basaltCoverShares = preCover[i] > 0.0 ? coverGrainSharesAt(ctx, i, true) : BasaltCoverGrainShare;
        const auto coverCut = preCover[i] > 0.0
            ? tectonics::cutCover(ctx.crust, i, std::min(cutRequest, preCover[i])) : tectonics::SurfaceCut{};
        const double rockWanted = std::min(maxRockRequest, std::max(0.0, cutRequest - coverCut.volume));
        const auto rockCut = rockWanted > 0.0 ? tectonics::cutBedrock(ctx.crust, ctx.grid.area, i, rockWanted) : tectonics::SurfaceCut{};
        if (!exchange.empty()) {
            const auto after = stocks();
            for (size_t part = 0; part < 4; ++part) exchange[i].removedM3[part] += prior[part] - after[part];
        }
        const double cutVol = coverCut.volume + rockCut.volume;
        if (!(cutVol > 0.0)) continue;
        releasedWater += rockCut.water;
        ocean::placeSurfaceWater(ctx.ocean, ctx.hydrology.freshwaterCellM3, ctx.hydrology.freshwaterVolume, i, rockCut.water);
        ctx.eroded += cutVol;
        SedimentLoad cutLoad{};
        addPartitionedGrain(cutLoad.felsic, coverCut.felsic, felsicCoverShares);
        addPartitionedGrain(cutLoad.basalt, coverCut.basalt, basaltCoverShares);
        addPartitionedGrain(cutLoad.felsic, rockCut.felsic, HillslopeRockGrainShare);
        addPartitionedGrain(cutLoad.basalt, rockCut.basalt, HillslopeRockGrainShare);
        SedimentLoad rem = cutLoad;
        for (uint8_t k = 0; k < deg; ++k) {
            if (!(edgeRate[k] > 0.0)) continue;
            const size_t nb = size_t(grid.neighbors[i][k]);
            const bool isLast = int(k) == lastIdx;
            const double share = edgeRate[k] / sumRate;
            for (size_t c = 0; c < GrainClassCount; ++c) {
                const double addF = std::max(0.0, isLast ? rem.felsic[c] : std::min(rem.felsic[c], cutLoad.felsic[c] * share));
                const double addB = std::max(0.0, isLast ? rem.basalt[c] : std::min(rem.basalt[c], cutLoad.basalt[c] * share));
                rem.felsic[c] -= addF;
                rem.basalt[c] -= addB;
                hillDep[nb].felsic[c] += addF;
                hillDep[nb].basalt[c] += addB;
            }
        }
    }
    for (size_t i = 0; i < n; ++i) {
        if (hillDep[i].total() <= 0.0) continue;
        const double hF = hillDep[i].totalFelsic(), hB = hillDep[i].totalBasalt();
        const double pF = ctx.crust.sediment[i], pB = ctx.crust.basaltSediment[i];
        ctx.crust.sediment[i] = pF + hF;
        ctx.crust.basaltSediment[i] = pB + hB;
        recordSurfaceGrainDeposit(ctx, i, pF, pB, hillDep[i]);
        if (!exchange.empty()) {
            exchange[i].depositedM3[0] += ctx.crust.sediment[i] - pF;
            exchange[i].depositedM3[1] += ctx.crust.basaltSediment[i] - pB;
        }
        ws.depositedLoad[i] += hillDep[i];
        ctx.deposited += tectonics::sedimentVolume(hF, hB);
    }
}

} // namespace derivean::hydrology::detail
