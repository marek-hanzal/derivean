#include "isostasy/fn/SurfaceCut.hpp"

#include "petrology/constant/Crust.hpp"
#include "planet/type/Planet.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "tectonics/type/CrustState.hpp"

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

double sedimentVolume(const tectonics::CrustState& crust, size_t cell) {
    return sedimentVolume(crust.sediment[cell], crust.basaltSediment.empty() ? 0.0 : crust.basaltSediment[cell]);
}

double sedimentVolume(const planet::Planet& planet, size_t cell) {
    return sedimentVolume(planet.crust, cell);
}

double residueVolume(double basaltEquivalentM3) {
    return basaltEquivalentM3 * petrology::BasaltDensity / petrology::ResidualDensity;
}

namespace {

SurfaceCut cutCoverState(tectonics::CrustState& crust, size_t cell, double volume) {
    const double cover = sedimentVolume(crust, cell);
    if (cover <= 0.0 || volume <= 0.0) return {};
    const double removed = std::min(cover, volume);
    const double fraction = removed / cover;
    const double felsic = removeRockStock(crust.sediment[cell], crust.sediment[cell] * fraction);
    const double basalt = crust.basaltSediment.empty() ? 0.0
        : removeRockStock(crust.basaltSediment[cell], crust.basaltSediment[cell] * fraction);
    return {felsic, basalt, 0.0, sedimentVolume(felsic, basalt)};
}

SurfaceCut cutBedrockState(tectonics::CrustState& crust, std::span<const double> cellArea, size_t cell, double volume) {
    if (volume <= 0.0) return {};
    const double priorBasalt = crust.basalt[cell];
    const double felsic = removeRockStock(crust.felsic[cell], volume);
    const double basalt = removeRockStock(crust.basalt[cell], volume - felsic);
    SurfaceCut cut{felsic, basalt, 0.0, felsic + basalt};
    if (!crust.alteredCrust.empty()) {
        auto& altered = crust.alteredCrust[cell];
        const double remaining = std::max(0.0, volume - cut.volume);
        const double basaltEquivalent = removeRockStock(altered.residue, remaining * petrology::ResidualDensity / petrology::BasaltDensity);
        cut.basalt += basaltEquivalent;
        cut.volume += residueVolume(basaltEquivalent);
        if (basalt > 0.0)
            cut.water = tectonics::cutCrustWater(altered, cellArea[cell], priorBasalt, basalt, tectonics::CrustSide::Surface);
    }
    return cut;
}

} // namespace

SurfaceCut cutCover(planet::Planet& planet, size_t cell, double volume) {
    return cutCoverState(planet.crust, cell, volume);
}

SurfaceCut cutBedrock(planet::Planet& planet, size_t cell, double volume) {
    return cutBedrockState(planet.crust, planet.grid->area, cell, volume);
}

SurfaceCut cutSurface(tectonics::CrustState& crust, std::span<const double> cellArea, size_t cell, double volume) {
    const double coverVolume = sedimentVolume(crust, cell);
    const auto cover = cutCoverState(crust, cell, volume);
    const auto rock = cutBedrockState(crust, cellArea, cell, volume - coverVolume);
    return {cover.felsic + rock.felsic, cover.basalt + rock.basalt, rock.water, cover.volume + rock.volume};
}

SurfaceCut cutSurface(planet::Planet& planet, size_t cell, double volume) {
    return cutSurface(planet.crust, planet.grid->area, cell, volume);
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
