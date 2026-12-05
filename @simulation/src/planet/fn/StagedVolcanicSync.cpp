#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/type/World.hpp"

#include "volcanism/fn/VolcanicTerrain.hpp"

#include <algorithm>
#include <cstddef>
#include <vector>

namespace derivean::planet {
namespace {

double debitMagmaticStock(tectonics::MagmaticStock& stock, double wanted, double& magmaticWater) noexcept {
    if (!(wanted > 0.0) || !(stock.volume > 0.0)) return 0.0;
    const double taken = std::min(stock.volume, wanted);
    const double frac = taken / stock.volume;
    stock.volume = std::max(0.0, stock.volume - taken);
    stock.enthalpy = std::max(0.0, stock.enthalpy * (1.0 - frac));
    const double releasedW = stock.water * frac;
    stock.water = std::max(0.0, stock.water - releasedW);
    if (releasedW > 0.0) {
        const double debited = std::min(magmaticWater, releasedW);
        magmaticWater -= debited;
    }
    return taken;
}

double debitCrustFallback(std::vector<double>& crustField, const std::vector<size_t>& priorityCells,
                          double wanted) noexcept {
    if (!(wanted > 0.0) || crustField.empty()) return 0.0;
    double rem = wanted;
    double taken = 0.0;
    for (size_t idx : priorityCells) {
        if (rem <= 0.0) break;
        if (idx >= crustField.size() || !(crustField[idx] > 0.0)) continue;
        const double take = std::min(crustField[idx], rem);
        crustField[idx] -= take;
        taken += take;
        rem -= take;
    }
    if (rem > 0.0) {
        for (double& cellVol : crustField) {
            if (rem <= 0.0) break;
            if (!(cellVol > 0.0)) continue;
            const double take = std::min(cellVol, rem);
            cellVol -= take;
            taken += take;
            rem -= take;
        }
    }
    return taken;
}

} // namespace

StagedVolcanicBaseline captureStagedVolcanicBaseline(const Planet& planet) {
    return StagedVolcanicBaseline{
        .liveVolcanicFelsic = planet.ledger.liveVolcanicFelsic,
        .liveVolcanicBasalt = planet.ledger.liveVolcanicBasalt,
        .magmaticCrust = planet.crust.magmaticCrust,
        .volcanicDeposits = planet.volcanicDeposits,
    };
}

bool preserveLiveVolcanicMutations(const Planet& livePlanet, StagedGeologyCommit& staged) {
    const auto& base = staged.volcanicBase;
    const double deltaF = std::max(0.0, livePlanet.ledger.liveVolcanicFelsic - base.liveVolcanicFelsic);
    const double deltaB = std::max(0.0, livePlanet.ledger.liveVolcanicBasalt - base.liveVolcanicBasalt);
    const bool depositsChanged = livePlanet.volcanicDeposits != base.volcanicDeposits;
    if (!(deltaF > 0.0) && !(deltaB > 0.0) && !depositsChanged) return false;

    Planet& dst = staged.stagedPlanet;
    const double prevMagmaWater = dst.ledger.magmaticWater;
    if (depositsChanged) dst.volcanicDeposits = livePlanet.volcanicDeposits;

    std::vector<size_t> emittingCells;
    double takenF = 0.0;
    double takenB = 0.0;
    const size_t nMag = std::min({base.magmaticCrust.size(), livePlanet.crust.magmaticCrust.size(),
                                  dst.crust.magmaticCrust.size()});
    for (size_t i = 0; i < nMag; ++i) {
        const auto& bCol = base.magmaticCrust[i];
        const auto& lCol = livePlanet.crust.magmaticCrust[i];
        auto& dCol = dst.crust.magmaticCrust[i];
        const double df = std::max(0.0, bCol.felsic.volume - lCol.felsic.volume);
        const double dl = std::max(0.0, bCol.lava.volume - lCol.lava.volume);
        const double di = std::max(0.0, bCol.intrusion.volume - lCol.intrusion.volume);
        if (df > 0.0 || dl > 0.0 || di > 0.0) emittingCells.push_back(i);
        if (df > 0.0 && takenF < deltaF) {
            takenF += debitMagmaticStock(dCol.felsic, std::min(df, deltaF - takenF), dst.ledger.magmaticWater);
        }
        if (dl > 0.0 && takenB < deltaB) {
            takenB += debitMagmaticStock(dCol.lava, std::min(dl, deltaB - takenB), dst.ledger.magmaticWater);
        }
        if (di > 0.0 && takenB < deltaB) {
            takenB += debitMagmaticStock(dCol.intrusion, std::min(di, deltaB - takenB), dst.ledger.magmaticWater);
        }
    }

    double remF = std::max(0.0, deltaF - takenF);
    if (remF > 0.0 && dst.ledger.interiorFelsic > 0.0) {
        const double take = std::min(dst.ledger.interiorFelsic, remF);
        dst.ledger.interiorFelsic -= take;
        takenF += take;
        remF -= take;
    }
    if (remF > 0.0) {
        takenF += debitCrustFallback(dst.crust.felsic, emittingCells, remF);
    }

    double remB = std::max(0.0, deltaB - takenB);
    if (remB > 0.0 && dst.ledger.interiorBasalt > 0.0) {
        const double take = std::min(dst.ledger.interiorBasalt, remB);
        dst.ledger.interiorBasalt -= take;
        takenB += take;
        remB -= take;
    }
    if (remB > 0.0) {
        takenB += debitCrustFallback(dst.crust.basalt, emittingCells, remB);
    }

    dst.ledger.liveVolcanicFelsic += takenF;
    dst.ledger.liveVolcanicBasalt += takenB;
    if (dst.ledger.magmaticWater != prevMagmaWater && !dst.crust.magmaticCrust.empty()) {
        dst.ledger.magmaticWater = magmaticWaterVolume(dst);
    }

    if (staged.surfacePublished && depositsChanged) {
        auto vctx = planetVolcanicVentContext(dst);
        volcanism::locateVolcanicVents(vctx);
    }
    return true;
}

} // namespace derivean::planet
