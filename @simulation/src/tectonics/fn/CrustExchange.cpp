#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/CrustInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/Mantle.hpp"
#include "planet/type/Planet.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/LidCooling.hpp"

#include <algorithm>
#include <vector>

namespace derivean::tectonics {

void remeltOpenCrust(planet::Planet& planet) {
    double dissolvedWater = 0.0;
    double returnedBasalt = 0.0, returnedFelsic = 0.0;
    for (int i = 0; i < planet.grid->cells; ++i) {
        if (lithosphereDepthAt(planet, std::size_t(i)) > 0.0) continue;
        returnedBasalt += planet.crust.basalt[i] + planet.crust.basaltSediment[i];
        returnedFelsic += planet.crust.felsic[i] + planet.crust.sediment[i];
        if (!planet.crust.alteredCrust.empty()) {
            auto& altered = planet.crust.alteredCrust[i];
            returnedBasalt += altered.residue;
            dissolvedWater += altered.shallowWater + altered.buriedWater;
            altered = {};
        }
        planet.crust.basalt[i] = planet.crust.basaltSediment[i] = planet.crust.felsic[i] = planet.crust.sediment[i] = 0.0;
        planet.crust.crustAge[i] = planet.tectonics.damage[i] = 0.0f;
        if (planet.tectonics.faultPlasticSlipM.size() == planet.crust.basalt.size())
            planet.tectonics.faultPlasticSlipM[i] = 0.0f;
        if (!planet.crust.cratonKeel.empty()) planet.crust.cratonKeel[i] = 0.0f;
    }
    planet.ledger.interiorBasalt += returnedBasalt;
    planet.ledger.interiorFelsic += returnedFelsic;
    releaseBoundWater(planet, dissolvedWater, CrustWaterDestination::MantleMelt);
}

void exchangeCrust(planet::Planet& planet, double dtYears, core::Workers* workers) {
    const grid::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const double seconds = dtYears * astronomy::JulianYear;
    const bool liquidSurface = planet.ocean.surfaceWater > 0.0 && planet.climate.surfaceKelvin < planet.state.boilingKelvin;
    const CrustExchangeContext ctx{
        .dtYears = dtYears,
        .seconds = seconds,
        .basalDiffSqM2 = 2.0 * mantle::SilicateThermalDiffusivity * std::max(0.0, seconds),
        .radScale = mantle::radiogenicHeatAt(planet.time),
        .hasLid = !planet.lid.solidLid.empty(),
        .hasAltered = !planet.crust.alteredCrust.empty(),
        .hasMantleTemp = !planet.mantleTemp.empty(),
        .hasDamage = !planet.tectonics.damage.empty(),
        .placeWater = liquidSurface && !planet.ocean.marineCellM3.empty(),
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
                exchangeCrustCell(planet, std::size_t(i), ctx, res);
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
        for (const auto& [cell, w] : res.surfaceWater) ocean::placeSurfaceWater(planet.ocean, planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterVolume, cell, w);
    }
    if (ctx.hasLid) planet.state.lithosphereM = lidVolume / surfaceArea;
    planet.ledger.interiorBasalt += returnedBasalt;
    releaseBoundWater(planet, dewateredSurface,
                      liquidSurface ? CrustWaterDestination::Surface : CrustWaterDestination::Vapor);
    releaseBoundWater(planet, remeltedWater, CrustWaterDestination::MantleMelt);
    releaseBoundWater(planet, founderedWater, CrustWaterDestination::Mantle);

    if (dtYears > 0.0 && !planet.crust.felsic.empty())
        stepCrustChannelFlow(planet, dtYears, seconds, ctx.radScale, workers);
}

} // namespace derivean::tectonics
