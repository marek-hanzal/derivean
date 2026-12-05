#include "tectonics/fn/CrustCut.hpp"

#include "petrology/constant/Crust.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::tectonics {
namespace {

double removeRockStock(double& stock, double volume) {
    const double before = stock;
    const double wanted = std::min(stock, volume);
    stock -= wanted;
    // Return the stock actually debited and never round a cut above the request.
    if (before - stock > wanted) stock = std::nextafter(stock, before);
    return before - stock;
}

} // namespace

double sedimentVolume(double felsic, double basalt) {
    return (felsic * petrology::FelsicDensity + basalt * petrology::BasaltDensity) / petrology::SedimentDensity;
}

double sedimentVolume(const CrustState& crust, std::size_t cell) {
    return sedimentVolume(crust.sediment[cell], crust.basaltSediment.empty() ? 0.0 : crust.basaltSediment[cell]);
}

double granuliteVolume(double basaltEquivalentM3) {
    return basaltEquivalentM3 * petrology::BasaltDensity / petrology::GarnetGranuliteDensity;
}

double residueVolume(double basaltEquivalentM3) {
    return basaltEquivalentM3 * petrology::BasaltDensity / petrology::ResidualDensity;
}

SurfaceCut cutCover(CrustState& crust, std::size_t cell, double volume) {
    const double cover = sedimentVolume(crust, cell);
    if (cover <= 0.0 || volume <= 0.0) return {};
    const double removed = std::min(cover, volume);
    const double fraction = removed / cover;
    const double felsic = removeRockStock(crust.sediment[cell], crust.sediment[cell] * fraction);
    const double basalt = crust.basaltSediment.empty() ? 0.0
        : removeRockStock(crust.basaltSediment[cell], crust.basaltSediment[cell] * fraction);
    if (cell < crust.surfaceGrainShares.size() && crust.sediment[cell] <= 0.0)
        crust.surfaceGrainShares[cell] = {};
    if (cell < crust.basaltSurfaceGrainShares.size()
        && (crust.basaltSediment.empty() || crust.basaltSediment[cell] <= 0.0))
        crust.basaltSurfaceGrainShares[cell] = {};
    return {felsic, basalt, 0.0, sedimentVolume(felsic, basalt)};
}

SurfaceCut cutBedrock(CrustState& crust, std::span<const double> cellArea, std::size_t cell, double volume) {
    if (volume <= 0.0) return {};
    const double priorBasalt = crust.basalt[cell];
    const double felsic = removeRockStock(crust.felsic[cell], volume);
    const double basalt = removeRockStock(crust.basalt[cell], volume - felsic);
    SurfaceCut cut{felsic, basalt, 0.0, felsic + basalt};
    if (!crust.alteredCrust.empty()) {
        auto& altered = crust.alteredCrust[cell];
        const double remGran = std::max(0.0, volume - cut.volume);
        if (remGran > 0.0 && altered.granulite > 0.0) {
            const double granEq = removeRockStock(altered.granulite, remGran * petrology::GarnetGranuliteDensity / petrology::BasaltDensity);
            cut.basalt += granEq;
            cut.volume += granuliteVolume(granEq);
        }
        const double remaining = std::max(0.0, volume - cut.volume);
        const double basaltEquivalent = removeRockStock(altered.residue, remaining * petrology::ResidualDensity / petrology::BasaltDensity);
        cut.basalt += basaltEquivalent;
        cut.volume += residueVolume(basaltEquivalent);
        if (basalt > 0.0)
            cut.water = cutCrustWater(altered, cellArea[cell], priorBasalt, basalt, CrustSide::Surface);
    }
    return cut;
}

SurfaceCut cutSurface(CrustState& crust, std::span<const double> cellArea, std::size_t cell, double volume) {
    const double coverVolume = sedimentVolume(crust, cell);
    const auto cover = cutCover(crust, cell, volume);
    const auto rock = cutBedrock(crust, cellArea, cell, volume - coverVolume);
    return {cover.felsic + rock.felsic, cover.basalt + rock.basalt, rock.water, cover.volume + rock.volume};
}

double rockBudgetError(const RockBudgetInput& input) {
    double felsic = input.interiorFelsic + input.liveVolcanicFelsic;
    double basalt = input.interiorBasalt + input.liveVolcanicBasalt;
    const auto& crust = input.crust;
    const auto& tectonics = input.tectonics;
    for (std::size_t i = 0; i < crust.felsic.size(); ++i) {
        felsic += crust.felsic[i] + crust.sediment[i];
        basalt += crust.basalt[i] + (crust.basaltSediment.empty() ? 0.0 : crust.basaltSediment[i]);
        if (!crust.primordialMafic.empty()) basalt += crust.primordialMafic[i];
        if (!crust.magmaticCrust.empty()) {
            felsic += crust.magmaticCrust[i].felsic.volume;
            basalt += crust.magmaticCrust[i].intrusion.volume + crust.magmaticCrust[i].lava.volume;
        }
        if (!crust.alteredCrust.empty()) basalt += crust.alteredCrust[i].residue + crust.alteredCrust[i].granulite;
        if (!tectonics.slabBasalt.empty()) {
            const auto& attached = tectonics.slabBasalt[i];
            basalt += std::accumulate(attached.begin(), attached.end(), 0.0);
        }
    }
    for (const auto& contact : tectonics.underthrust) {
        const auto stock = slabPathInventory(contact.path);
        felsic += stock.felsicSediment;
        basalt += stock.basalt + stock.basaltSediment + stock.residue;
    }
    const double gainedFelsic = input.felsicFromBasalt;
    const double expectedFelsic = input.initialFelsic + gainedFelsic;
    const double expectedBasalt = input.initialBasalt - gainedFelsic * petrology::FelsicDensity / petrology::BasaltDensity;
    const double ef = expectedFelsic > 0.0 ? std::abs(felsic - expectedFelsic) / expectedFelsic
        : (input.initialBasalt > 0.0 ? std::abs(felsic) / input.initialBasalt : std::abs(felsic));
    const double eb = input.initialBasalt > 0.0 ? std::abs(basalt - expectedBasalt) / input.initialBasalt : 0.0;
    return std::max(ef, eb);
}

} // namespace derivean::tectonics
