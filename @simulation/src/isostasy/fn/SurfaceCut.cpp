#include "isostasy/fn/SurfaceCut.hpp"

#include "petrology/constant/Crust.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/fn/Tectonics.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::isostasy {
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

double sedimentVolume(const planet::Planet& planet, size_t cell) {
    return sedimentVolume(planet.crust.sediment[cell], planet.crust.basaltSediment.empty() ? 0.0 : planet.crust.basaltSediment[cell]);
}

double residueVolume(double basaltEquivalentM3) {
    return basaltEquivalentM3 * petrology::BasaltDensity / petrology::ResidualDensity;
}

SurfaceCut cutCover(planet::Planet& planet, size_t cell, double volume) {
    const double cover = sedimentVolume(planet, cell);
    if (cover <= 0.0 || volume <= 0.0) return {};
    const double removed = std::min(cover, volume);
    const double fraction = removed / cover;
    const double felsic = removeRockStock(planet.crust.sediment[cell], planet.crust.sediment[cell] * fraction);
    const double basalt = planet.crust.basaltSediment.empty() ? 0.0
        : removeRockStock(planet.crust.basaltSediment[cell], planet.crust.basaltSediment[cell] * fraction);
    return {felsic, basalt, 0.0, sedimentVolume(felsic, basalt)};
}

SurfaceCut cutBedrock(planet::Planet& planet, size_t cell, double volume) {
    if (volume <= 0.0) return {};
    const double priorBasalt = planet.crust.basalt[cell];
    const double felsic = removeRockStock(planet.crust.felsic[cell], volume);
    const double basalt = removeRockStock(planet.crust.basalt[cell], volume - felsic);
    SurfaceCut cut{felsic, basalt, 0.0, felsic + basalt};
    if (!planet.crust.alteredCrust.empty()) {
        auto& altered = planet.crust.alteredCrust[cell];
        const double remaining = std::max(0.0, volume - cut.volume);
        const double basaltEquivalent = removeRockStock(altered.residue, remaining * petrology::ResidualDensity / petrology::BasaltDensity);
        cut.basalt += basaltEquivalent;
        cut.volume += residueVolume(basaltEquivalent);
        if (basalt > 0.0)
            cut.water = tectonics::cutCrustWater(altered, planet.grid->area[cell], priorBasalt, basalt, tectonics::CrustSide::Surface);
    }
    return cut;
}

SurfaceCut cutSurface(planet::Planet& planet, size_t cell, double volume) {
    const double coverVolume = sedimentVolume(planet, cell);
    const auto cover = cutCover(planet, cell, volume);
    const auto rock = cutBedrock(planet, cell, volume - coverVolume);
    return {cover.felsic + rock.felsic, cover.basalt + rock.basalt, rock.water, cover.volume + rock.volume};
}

double rockBudgetError(const planet::Planet& planet) {
    double felsic = planet.ledger.interiorFelsic + planet.ledger.liveVolcanicFelsic;
    double basalt = planet.ledger.interiorBasalt + planet.ledger.liveVolcanicBasalt;
    for (size_t i = 0; i < planet.crust.felsic.size(); ++i) {
        felsic += planet.crust.felsic[i] + planet.crust.sediment[i];
        basalt += planet.crust.basalt[i] + (planet.crust.basaltSediment.empty() ? 0.0 : planet.crust.basaltSediment[i]);
        if (!planet.crust.primordialMafic.empty()) basalt += planet.crust.primordialMafic[i];
        if (!planet.crust.magmaticCrust.empty()) {
            felsic += planet.crust.magmaticCrust[i].felsic.volume;
            basalt += planet.crust.magmaticCrust[i].intrusion.volume + planet.crust.magmaticCrust[i].lava.volume;
        }
        if (!planet.crust.alteredCrust.empty()) basalt += planet.crust.alteredCrust[i].residue;
        basalt += tectonics::slabVolumeAt(planet, i);
    }
    for (const auto& contact : planet.tectonics.underthrust) {
        const auto stock = tectonics::slabPathInventory(contact.path);
        felsic += stock.felsicSediment;
        basalt += stock.basalt + stock.basaltSediment + stock.residue;
    }
    const double gainedFelsic = planet.ledger.felsicFromBasalt;
    const double expectedFelsic = planet.ledger.initialFelsic + gainedFelsic;
    const double expectedBasalt = planet.ledger.initialBasalt - gainedFelsic * petrology::FelsicDensity / petrology::BasaltDensity;
    const double ef = expectedFelsic > 0.0 ? std::abs(felsic - expectedFelsic) / expectedFelsic
        : (planet.ledger.initialBasalt > 0.0 ? std::abs(felsic) / planet.ledger.initialBasalt : std::abs(felsic));
    const double eb = planet.ledger.initialBasalt > 0.0 ? std::abs(basalt - expectedBasalt) / planet.ledger.initialBasalt : 0.0;
    return std::max(ef, eb);
}

} // namespace derivean::isostasy
