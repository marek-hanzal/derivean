#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/CrustInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/type/OceanState.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/BasinSubsidence.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <vector>

namespace derivean::tectonics {

void remeltOpenCrust(const RemeltCrustContext& ctx) {
    double dissolvedWater = 0.0;
    double returnedBasalt = 0.0, returnedFelsic = 0.0;
    for (int i = 0; i < ctx.grid.cells; ++i) {
        if (lithosphereDepthAt(ctx.lid, ctx.lithosphereM, std::size_t(i)) > 0.0) continue;
        returnedBasalt += ctx.crust.basalt[i] + ctx.crust.basaltSediment[i];
        returnedFelsic += ctx.crust.felsic[i] + ctx.crust.sediment[i];
        if (!ctx.crust.alteredCrust.empty()) {
            auto& altered = ctx.crust.alteredCrust[i];
            returnedBasalt += altered.residue + altered.granulite;
            dissolvedWater += altered.shallowWater + altered.buriedWater + altered.sedimentPoreWater;
            altered = {};
        }
        ctx.crust.basalt[i] = ctx.crust.basaltSediment[i] = ctx.crust.felsic[i] = ctx.crust.sediment[i] = 0.0;
        ctx.crust.crustAge[i] = ctx.tectonics.damage[i] = 0.0f;
        if (ctx.tectonics.faultPlasticSlipM.size() == ctx.crust.basalt.size())
            ctx.tectonics.faultPlasticSlipM[i] = 0.0f;
        if (!ctx.crust.cratonKeel.empty()) ctx.crust.cratonKeel[i] = 0.0f;
        if (!ctx.crust.underplateAnomalyK.empty()) ctx.crust.underplateAnomalyK[i] = 0.0f;
    }
    ctx.interiorBasalt += returnedBasalt;
    ctx.interiorFelsic += returnedFelsic;
    releaseBoundWater(ctx.crust.alteredCrust, ctx.water, dissolvedWater, CrustWaterDestination::MantleMelt);
}

void exchangeCrust(const CrustExchangeInput& in, double dtYears, core::Workers* workers) {
    const grid::IcoGrid& grid = in.grid;
    const int n = grid.cells;
    const double seconds = dtYears * astronomy::JulianYear;
    const bool liquidSurface = in.surfaceKelvin < in.boilingKelvin;
    const CrustExchangeContext ctx{
        .dtYears = dtYears,
        .seconds = seconds,
        .radScale = mantle::radiogenicHeatAt(in.ageYears),
        .hasLid = !in.lid.solidLid.empty(),
        .hasAltered = !in.crust.alteredCrust.empty(),
        .hasMantleTemp = !in.mantleTemp.empty(),
        .hasDamage = !in.tectonics.damage.empty(),
        .placeWater = liquidSurface && (!in.ocean.marineCellM3.empty() || !in.freshwaterCellM3.empty()),
    };

    const int blockSize = n <= 8192 ? 256 : 1024;
    const int blockCount = (n + blockSize - 1) / blockSize;
    std::vector<CrustExchangeBlockResult> results(static_cast<std::size_t>(blockCount));

    const auto processBlocks = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            auto& res = results[std::size_t(b)];
            const int first = b * blockSize;
            const int last = std::min(first + blockSize, n);
            for (int i = first; i < last; ++i)
                exchangeCrustCell(in, std::size_t(i), ctx, res);
        }
    };
    if (workers && n >= 1024 && blockCount > 1) workers->parallelFor(blockCount, processBlocks);
    else processBlocks(0, blockCount);

    double remeltedWater = 0.0, founderedWater = 0.0, dewateredSurface = 0.0;
    double returnedBasalt = 0.0, lidVolume = 0.0, surfaceArea = 0.0;
    for (const auto& res : results) {
        remeltedWater += res.remeltedWater;
        founderedWater += res.founderedWater;
        dewateredSurface += res.dewateredSurface;
        returnedBasalt += res.returnedBasalt;
        lidVolume += res.lidVolume;
        surfaceArea += res.surfaceArea;
        for (const auto& [cell, w] : res.surfaceWater)
            ocean::placeSurfaceWater(in.ocean, in.freshwaterCellM3, in.freshwaterVolume, cell, w);
    }
    if (ctx.hasLid) in.lithosphereM = lidVolume / surfaceArea;
    in.interiorBasalt += returnedBasalt;
    releaseBoundWater(in.crust.alteredCrust, in.water, dewateredSurface,
                      liquidSurface ? CrustWaterDestination::Surface : CrustWaterDestination::Vapor);
    releaseBoundWater(in.crust.alteredCrust, in.water, remeltedWater, CrustWaterDestination::MantleMelt);
    releaseBoundWater(in.crust.alteredCrust, in.water, founderedWater, CrustWaterDestination::Mantle);

    if (dtYears > 0.0)
        stepBasinSubsidence(in, dtYears, seconds, ctx.radScale, workers);
    if (dtYears > 0.0 && !in.crust.felsic.empty())
        stepCrustChannelFlow(in, dtYears, seconds, ctx.radScale, workers);
}

} // namespace derivean::tectonics
