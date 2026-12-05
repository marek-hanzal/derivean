#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/PlanetEvolution.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::planet {
namespace {

constexpr double StratigraphicEpisodeYears = 25.0e6;
constexpr double StratigraphicIdResolutionYears = 1.0e5; // 100 kyr -> 16-bit epoch covers > 6.5 Ga without wrap

uint32_t regionalUnitId(const tectonics::CellFabric& cell, double ageYears,
                        tectonics::StratigraphicLithology lith,
                        tectonics::StratigraphicGrainClass grain) {
    // Continue the current formation ID when uninterrupted deposition of the same facies occurs within one episode.
    if (cell.strataCount > 0) {
        const auto& top = cell.strata[cell.strataCount - 1];
        if (top.unitId != 0 && top.lithology == lith && top.grainClass == grain
            && std::abs(ageYears - double(top.depositionAgeYears)) <= StratigraphicEpisodeYears) {
            return top.unitId;
        }
    }
    const uint32_t epoch = uint32_t(std::max(0.0, ageYears) / StratigraphicIdResolutionYears) & 0xFFFFu;
    const uint32_t base = (epoch << 8) | (uint32_t(lith) << 4) | (uint32_t(grain) & 0xFu);
    const uint8_t n = std::min<uint8_t>(cell.strataCount, uint8_t(tectonics::MaxStratigraphicUnits));
    for (uint32_t cycle = 0; cycle < 16u; ++cycle) {
        const uint32_t candidate = ((0x53u + cycle) << 24) | base;
        bool collides = false;
        for (uint8_t s = 0; s < n; ++s) if (cell.strata[s].unitId == candidate) { collides = true; break; }
        if (!collides) return candidate;
    }
    return 0x53000000u | base;
}

} // namespace

void applySurfaceStratigraphyStep(Planet& planet, std::span<const tectonics::SurfaceExchange> stepExchange,
                                  double /*dtYears*/, StratigraphicProducer producer) {
    if (!planet.grid) return;
    const auto& grid = *planet.grid;
    const std::size_t n = stepExchange.size();
    const bool hasFabric = planet.tectonics.fabric.cells.size() == n, hasElev = planet.topography.elevation.size() == n;
    const bool useFluvialBudget = (producer == StratigraphicProducer::Fluvial) && planet.hydrology.sedimentBudgetM3.size() == n;
    const bool hasOcean = planet.ocean.surfaceWater > 0.0 && hasElev;

    for (std::size_t i = 0; i < n; ++i) {
        double cutM3 = 0.0;
        for (std::size_t k = 0; k < 4; ++k) {
            planet.hydrology.landformExchange[i].removedM3[k] += stepExchange[i].removedM3[k];
            cutM3 += stepExchange[i].removedM3[k];
        }
        const double depFelsicM3 = stepExchange[i].depositedM3[0], depBasaltM3 = stepExchange[i].depositedM3[1];
        planet.hydrology.landformExchange[i].depositedM3[0] += depFelsicM3;
        planet.hydrology.landformExchange[i].depositedM3[1] += depBasaltM3;
        if (!hasFabric || !(grid.area[i] > 0.0)) continue;
        const double area = grid.area[i];
        auto& cell = planet.tectonics.fabric.cells[i];
        if (cutM3 > 0.0) {
            const double cutM = cutM3 / area;
            cell.cumulativeExhumationM += float(cutM);
            tectonics::erodeStratigraphicColumn(cell, cutM);
        }
        const double depM3 = std::max(0.0, depFelsicM3) + std::max(0.0, depBasaltM3);
        const double depM = depM3 / area;
        if (!(depM3 > 0.0) || depM < 1.0e-4) continue;

        const double head = hasOcean ? ocean::marineLevelAt(planet.ocean, planet.topography.elevation, i) : ocean::DryWaterLevel;
        const bool submerged = head != ocean::DryWaterLevel && head > (hasElev ? double(planet.topography.elevation[i]) : 0.0);
        // Classify grain size strictly from the active producer (Aeolian sand never inherits fluvial clay).
        const bool felsicDom = depFelsicM3 >= depBasaltM3;
        auto grain = (producer == StratigraphicProducer::Aeolian || !submerged)
            ? (felsicDom ? tectonics::StratigraphicGrainClass::FelsicCoarse : tectonics::StratigraphicGrainClass::BasaltCoarse)
            : (felsicDom ? tectonics::StratigraphicGrainClass::FelsicFine : tectonics::StratigraphicGrainClass::BasaltFine);
        if (useFluvialBudget) {
            const auto& b = planet.hydrology.sedimentBudgetM3[i].volumeM3;
            if (b[0] + b[1] + b[2] + b[3] > 0.0) {
                std::size_t bestClass = 0;
                for (std::size_t c = 1; c < 4; ++c) if (b[c] > b[bestClass]) bestClass = c;
                grain = tectonics::StratigraphicGrainClass(bestClass);
            }
        }
        // SurfaceExchange carries 100% clastic silicate volumes (never relabel clastic mud as Limestone/Evaporite).
        const bool activeGlacial = (producer == StratigraphicProducer::Fluvial)
            && ((i < planet.ice.thicknessM.size() && planet.ice.thicknessM[i] > 0.0f)
                || (i < planet.ice.ablationMeltM3Yr.size() && planet.ice.ablationMeltM3Yr[i] > 0.0));
        auto lith = tectonics::StratigraphicLithology::Mudstone;
        if (activeGlacial) {
            lith = tectonics::StratigraphicLithology::Conglomerate;
            grain = felsicDom ? tectonics::StratigraphicGrainClass::FelsicCoarse : tectonics::StratigraphicGrainClass::BasaltCoarse;
        } else if (grain == tectonics::StratigraphicGrainClass::FelsicCoarse) {
            lith = (producer != StratigraphicProducer::Aeolian && cell.regime == tectonics::TectonicRegime::CollisionalOrogen && depM > 5.0)
                ? tectonics::StratigraphicLithology::Conglomerate : tectonics::StratigraphicLithology::Sandstone;
        } else if (grain == tectonics::StratigraphicGrainClass::BasaltCoarse) {
            lith = tectonics::StratigraphicLithology::Sandstone;
        }
        tectonics::StratigraphicUnit unit{};
        unit.unitId = activeGlacial
            ? (0x47000000u | ((uint32_t(std::max(0.0, planet.time) / StratigraphicIdResolutionYears) & 0xFFFFu) << 8)
               | (uint32_t(lith) << 4) | (uint32_t(grain) & 0xFu))
            : regionalUnitId(cell, planet.time, lith, grain);
        unit.lithology = lith; unit.grainClass = grain;
        unit.depositionAgeYears = float(planet.time); unit.thicknessM = float(depM);
        unit.provenanceFelsicShare = float(std::clamp(depFelsicM3 / depM3, 0.0, 1.0));
        unit.porosity = (lith == tectonics::StratigraphicLithology::Sandstone || lith == tectonics::StratigraphicLithology::Conglomerate) ? 0.45f : 0.54f;
        unit.cementation = 0.20f; unit.peakTempK = float(std::max(150.0, planet.climate.surfaceKelvin));
        unit.competence = tectonics::lithologyCompetence(lith, unit.cementation, float(planet.climate.surfaceKelvin), 0.0f);
        tectonics::depositStratigraphicUnit(cell, unit);
    }
}

// Post-Snowball Earth super-melt stratigraphy (Hoffman et al. 1998, Science 281, 1342-1346):
// deposits glacial diamictite/tillite (Conglomerate, 0x47) strictly from real glacial sediment stock
// (conservatively transferring meltout till from glaciated cells with real cover to adjacent shelves;
// strictly 0 m on cells with zero glacial source), overlain by chemical cap carbonate (Limestone, 0x43).
double depositSnowballCapCarbonatePulse(Planet& planet, double precipitatedCarbonateMol) {
    constexpr double CalciteMolarVolumeM3 = 0.1000869 / 2710.0; // m^3/mol CaCO3
    const double totalCalciteM3 = std::max(0.0, precipitatedCarbonateMol) * CalciteMolarVolumeM3;
    if (!planet.grid || !(totalCalciteM3 > 0.0)) { planet.state.capCarbonatePulseM = 0.0; return 0.0; }
    const auto& grid = *planet.grid;
    const std::size_t n = std::size_t(grid.cells);
    const bool hasFabric = planet.tectonics.fabric.cells.size() == n, hasElev = planet.topography.elevation.size() == n;
    const bool hasOcean = planet.ocean.surfaceWater > 0.0 && hasElev;
    const uint32_t epoch = uint32_t(std::max(0.0, planet.time) / StratigraphicIdResolutionYears) & 0xFFFFu;
    const uint32_t capCarbId = 0x43000000u | (epoch << 8)
        | (uint32_t(tectonics::StratigraphicLithology::Limestone) << 4) | uint32_t(tectonics::StratigraphicGrainClass::Chemical);

    std::vector<double> weights(n, 0.0), depths(n, 0.0);
    double totalWeight = 0.0, receivingArea = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double area = grid.area[i];
        if (!(area > 0.0)) continue;
        const double head = hasOcean ? ocean::marineLevelAt(planet.ocean, planet.topography.elevation, i) : ocean::DryWaterLevel;
        const double elev = hasElev ? double(planet.topography.elevation[i]) : 0.0;
        const double depth = (head != ocean::DryWaterLevel && head > elev) ? (head - elev) : 0.0;
        depths[i] = depth;
        const double w = depth > 0.0 ? (depth <= 500.0 ? 3.0 * area : area) : 0.0;
        if (w > 0.0) { weights[i] = w; totalWeight += w; receivingArea += area; }
    }
    if (!(totalWeight > 0.0) || !(receivingArea > 0.0)) { planet.state.capCarbonatePulseM = 0.0; return 0.0; }

    const float surfK = float(std::max(150.0, planet.climate.surfaceKelvin));
    if (!hasFabric) { planet.state.capCarbonatePulseM = totalCalciteM3 / receivingArea; return planet.state.capCarbonatePulseM; }
    const auto hadLocalIce = [&](std::size_t i) {
        return (i < planet.ice.occupancyYears.size() && planet.ice.occupancyYears[i] > 0.0f)
            || (i < planet.ice.thicknessM.size() && planet.ice.thicknessM[i] > 0.0f)
            || (i < planet.ice.fluxIntegralM2.size() && planet.ice.fluxIntegralM2[i] > 0.0f)
            || (i < planet.ice.ablationMeltM3Yr.size() && planet.ice.ablationMeltM3Yr[i] > 0.0);
    };
    const bool hasSed = planet.crust.sediment.size() == n, hasBasSed = planet.crust.basaltSediment.size() == n;
    std::vector<double> deliveredF(n, 0.0), deliveredB(n, 0.0);
        // Pass 1: conservatively transfer real glacial sediment from glaciated land to adjacent shelves.
        if (hasSed) {
            std::vector<double> debitF(n, 0.0), debitB(n, 0.0);
            for (std::size_t g = 0; g < n; ++g) {
                if (depths[g] > 0.0 || !hadLocalIce(g) || !(grid.area[g] > 0.0)) continue;
                const double sedF = std::max(0.0, planet.crust.sediment[g]);
                const double sedB = hasBasSed ? std::max(0.0, planet.crust.basaltSediment[g]) : 0.0;
                if (!(sedF + sedB > 0.0)) continue;
                double shelfArea = 0.0;
                for (uint8_t k = 0; k < grid.degree[g]; ++k) {
                    const std::size_t nb = std::size_t(grid.neighbors[g][k]);
                    if (depths[nb] > 0.0 && depths[nb] <= 1500.0 && grid.area[nb] > 0.0) shelfArea += grid.area[nb];
                }
                if (!(shelfArea > 0.0)) continue;
                const double iceProxy = (g < planet.ice.occupancyYears.size() ? double(planet.ice.occupancyYears[g]) * 1.0e-5 : 0.0)
                                      + (g < planet.ice.thicknessM.size() ? double(planet.ice.thicknessM[g]) * 2.0e-3 : 0.0);
                const double frac = std::clamp(0.15 + 0.10 * iceProxy, 0.0, 0.35), df = sedF * frac, db = sedB * frac;
                debitF[g] = df; debitB[g] = db;
                for (uint8_t k = 0; k < grid.degree[g]; ++k) {
                    const std::size_t nb = std::size_t(grid.neighbors[g][k]);
                    if (depths[nb] > 0.0 && depths[nb] <= 1500.0 && grid.area[nb] > 0.0) {
                        const double share = grid.area[nb] / shelfArea;
                        deliveredF[nb] += df * share; deliveredB[nb] += db * share;
                    }
                }
            }
            for (std::size_t i = 0; i < n; ++i) {
                if (debitF[i] > 0.0 || debitB[i] > 0.0) {
                    planet.crust.sediment[i] = std::max(0.0, planet.crust.sediment[i] - debitF[i]);
                    if (hasBasSed) planet.crust.basaltSediment[i] = std::max(0.0, planet.crust.basaltSediment[i] - debitB[i]);
                    const double cutBulk = tectonics::sedimentVolume(debitF[i], debitB[i]);
                    planet.ledger.eroded += cutBulk;
                    tectonics::erodeStratigraphicColumn(planet.tectonics.fabric.cells[i], cutBulk / grid.area[i]);
                }
                if (deliveredF[i] > 0.0 || deliveredB[i] > 0.0) {
                    planet.crust.sediment[i] += deliveredF[i];
                    if (hasBasSed) planet.crust.basaltSediment[i] += deliveredB[i];
                    planet.ledger.deposited += tectonics::sedimentVolume(deliveredF[i], deliveredB[i]);
                }
            }
        }
        // Pass 2: deposit glacial tillite ONLY where real glacial sediment exists/arrived, then cap carbonate.
        const auto recordUnit = [&](tectonics::CellFabric& c, uint32_t id, tectonics::StratigraphicLithology lith,
                                    tectonics::StratigraphicGrainClass gc, double thM, float fSh, float por, float cem) {
            tectonics::StratigraphicUnit u{};
            u.unitId = id; u.lithology = lith; u.grainClass = gc; u.depositionAgeYears = float(planet.time);
            u.thicknessM = thM; u.provenanceFelsicShare = fSh; u.porosity = por; u.cementation = cem; u.peakTempK = surfK;
            u.competence = tectonics::lithologyCompetence(lith, cem, surfK, 0.0f);
            tectonics::depositStratigraphicUnit(c, u);
        };
        for (std::size_t i = 0; i < n; ++i) {
            const double area = grid.area[i];
            if (!(area > 0.0)) continue;
            auto& cell = planet.tectonics.fabric.cells[i];
            const double delivBulk = tectonics::sedimentVolume(deliveredF[i], deliveredB[i]);
            double tillM = 0.0, fShare = 0.5;
            if (delivBulk > 0.0) {
                tillM = delivBulk / area;
                const double sTot = deliveredF[i] + deliveredB[i];
                fShare = sTot > 0.0 ? std::clamp(deliveredF[i] / sTot, 0.0, 1.0) : 0.5;
            } else if (hadLocalIce(i) && hasSed) {
                const bool hasRecentTill = cell.strataCount > 0 && ((cell.strata[cell.strataCount - 1].unitId >> 24) == 0x47u)
                    && std::abs(planet.time - double(cell.strata[cell.strataCount - 1].depositionAgeYears)) <= 5.0e6;
                if (!hasRecentTill) {
                    const double sF = std::max(0.0, planet.crust.sediment[i]);
                    const double sB = hasBasSed ? std::max(0.0, planet.crust.basaltSediment[i]) : 0.0;
                    const double sedCoverM = tectonics::sedimentVolume(sF, sB) / area;
                    double existingStrataM = 0.0;
                    for (uint8_t s = 0; s < cell.strataCount; ++s) existingStrataM += std::max(0.0, double(cell.strata[s].thicknessM));
                    if (sedCoverM > existingStrataM + 1.0e-4) {
                        tillM = sedCoverM - existingStrataM;
                        fShare = (sF + sB) > 0.0 ? std::clamp(sF / (sF + sB), 0.0, 1.0) : 0.5;
                    }
                }
            }
            if (tillM >= 1.0e-4) {
                const auto gc = fShare >= 0.5 ? tectonics::StratigraphicGrainClass::FelsicCoarse : tectonics::StratigraphicGrainClass::BasaltCoarse;
                const uint32_t tid = 0x47000000u | (epoch << 8) | (uint32_t(tectonics::StratigraphicLithology::Conglomerate) << 4) | uint32_t(gc);
                recordUnit(cell, tid, tectonics::StratigraphicLithology::Conglomerate, gc, tillM, float(fShare), 0.32f, 0.25f);
            }
            if (weights[i] > 0.0) {
                const double capThickM = (totalCalciteM3 * (weights[i] / totalWeight)) / area;
                if (capThickM >= 1.0e-4)
                    recordUnit(cell, capCarbId, tectonics::StratigraphicLithology::Limestone,
                               tectonics::StratigraphicGrainClass::Chemical, capThickM, 0.0f, 0.28f, 0.45f);
            }
        }
    planet.state.capCarbonatePulseM = totalCalciteM3 / receivingArea;
    return planet.state.capCarbonatePulseM;
}

} // namespace derivean::planet
