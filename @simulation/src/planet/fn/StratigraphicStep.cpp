#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/PlanetEvolution.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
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
    for (uint32_t cycle = 0; cycle < 16u; ++cycle) {
        const uint32_t candidate = ((0x53u + cycle) << 24) | base;
        bool collides = false;
        const uint8_t n = std::min<uint8_t>(cell.strataCount, uint8_t(tectonics::MaxStratigraphicUnits));
        for (uint8_t s = 0; s < n; ++s) {
            if (cell.strata[s].unitId == candidate) { collides = true; break; }
        }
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
    const bool hasFabric = planet.tectonics.fabric.cells.size() == n;
    const bool useFluvialBudget = (producer == StratigraphicProducer::Fluvial)
        && planet.hydrology.sedimentBudgetM3.size() == n;
    const bool hasElev = planet.topography.elevation.size() == n;
    const bool hasOcean = planet.ocean.surfaceWater > 0.0 && hasElev;

    for (std::size_t i = 0; i < n; ++i) {
        double cutM3 = 0.0;
        for (std::size_t k = 0; k < 4; ++k) {
            planet.hydrology.landformExchange[i].removedM3[k] += stepExchange[i].removedM3[k];
            cutM3 += stepExchange[i].removedM3[k];
        }
        const double depFelsicM3 = stepExchange[i].depositedM3[0];
        const double depBasaltM3 = stepExchange[i].depositedM3[1];
        planet.hydrology.landformExchange[i].depositedM3[0] += depFelsicM3;
        planet.hydrology.landformExchange[i].depositedM3[1] += depBasaltM3;

        if (!hasFabric) continue;
        const double area = grid.area[i];
        if (!(area > 0.0)) continue;
        auto& cell = planet.tectonics.fabric.cells[i];

        if (cutM3 > 0.0) {
            const double cutM = cutM3 / area;
            cell.cumulativeExhumationM += float(cutM);
            tectonics::erodeStratigraphicColumn(cell, cutM);
        }

        const double depM3 = std::max(0.0, depFelsicM3) + std::max(0.0, depBasaltM3);
        if (!(depM3 > 0.0)) continue;
        const double depM = depM3 / area;
        if (depM < 1.0e-4) continue;

        const double head = hasOcean ? ocean::marineLevelAt(planet.ocean, planet.topography.elevation, i)
                                     : ocean::DryWaterLevel;
        const double elev = hasElev ? double(planet.topography.elevation[i]) : 0.0;
        const bool submerged = head != ocean::DryWaterLevel && head > elev;

        // Classify grain size strictly from the active producer: Aeolian wind deposits saltating
        // sand (never inheriting stale fluvial clay from hydrology.sedimentBudgetM3); Fluvial reads
        // #60's 4-class SedimentClassBudget when populated; Coastal infers from marine/subaerial setting.
        const bool felsicDom = depFelsicM3 >= depBasaltM3;
        tectonics::StratigraphicGrainClass grain = (producer == StratigraphicProducer::Aeolian || !submerged)
            ? (felsicDom ? tectonics::StratigraphicGrainClass::FelsicCoarse
                         : tectonics::StratigraphicGrainClass::BasaltCoarse)
            : (felsicDom ? tectonics::StratigraphicGrainClass::FelsicFine
                         : tectonics::StratigraphicGrainClass::BasaltFine);
        if (useFluvialBudget) {
            const auto& b = planet.hydrology.sedimentBudgetM3[i].volumeM3;
            const double bTot = b[0] + b[1] + b[2] + b[3];
            if (bTot > 0.0) {
                std::size_t bestClass = 0;
                for (std::size_t c = 1; c < 4; ++c) if (b[c] > b[bestClass]) bestClass = c;
                grain = tectonics::StratigraphicGrainClass(bestClass);
            }
        }

        // SurfaceExchange carries 100% clastic silicate volumes (felsic/basalt) with zero carbonate
        // or halite chemical mass supply — never relabel clastic mud as Limestone or Evaporite.
        tectonics::StratigraphicLithology lith = tectonics::StratigraphicLithology::Mudstone;
        if (grain == tectonics::StratigraphicGrainClass::FelsicCoarse) {
            lith = (producer != StratigraphicProducer::Aeolian
                    && cell.regime == tectonics::TectonicRegime::CollisionalOrogen && depM > 5.0)
                ? tectonics::StratigraphicLithology::Conglomerate
                : tectonics::StratigraphicLithology::Sandstone;
        } else if (grain == tectonics::StratigraphicGrainClass::BasaltCoarse) {
            lith = tectonics::StratigraphicLithology::Sandstone;
        }

        tectonics::StratigraphicUnit unit{};
        unit.unitId = regionalUnitId(cell, planet.time, lith, grain);
        unit.lithology = lith;
        unit.grainClass = grain;
        unit.depositionAgeYears = float(planet.time);
        unit.thicknessM = float(depM);
        unit.provenanceFelsicShare = float(std::clamp(depFelsicM3 / depM3, 0.0, 1.0));
        unit.porosity = (lith == tectonics::StratigraphicLithology::Sandstone
                         || lith == tectonics::StratigraphicLithology::Conglomerate) ? 0.45f : 0.54f;
        unit.cementation = 0.20f;
        unit.competence = tectonics::lithologyCompetence(lith, unit.cementation, float(planet.climate.surfaceKelvin), 0.0f);
        unit.peakTempK = float(std::max(150.0, planet.climate.surfaceKelvin));
        tectonics::depositStratigraphicUnit(cell, unit);
    }
}

// Post-Snowball Earth super-melt stratigraphy (Hoffman et al. 1998, Science 281, 1342-1346):
// deposits glacial diamictite/tillite (Conglomerate glacial facies, prefix 0x47) across glaciated
// continents and shelves, immediately overlain by a global cap-carbonate (Limestone, Chemical,
// prefix 0x43) pulse whose solid CaCO3 volume equals `precipitatedCarbonateMol * V_mol(CaCO3)`.
double depositSnowballCapCarbonatePulse(Planet& planet, double precipitatedCarbonateMol) {
    constexpr double CalciteMolarVolumeM3 = 0.1000869 / 2710.0; // m^3/mol CaCO3
    const double totalCalciteM3 = std::max(0.0, precipitatedCarbonateMol) * CalciteMolarVolumeM3;
    if (!planet.grid || !(totalCalciteM3 > 0.0)) {
        planet.state.capCarbonatePulseM = 0.0;
        return 0.0;
    }
    const auto& grid = *planet.grid;
    const std::size_t n = std::size_t(grid.cells);
    const bool hasFabric = planet.tectonics.fabric.cells.size() == n;
    const bool hasElev = planet.topography.elevation.size() == n;
    const bool hasOcean = planet.ocean.surfaceWater > 0.0 && hasElev;
    const uint32_t epoch = uint32_t(std::max(0.0, planet.time) / StratigraphicIdResolutionYears) & 0xFFFFu;
    const uint32_t tilliteId = 0x47000000u | (epoch << 8)
        | (uint32_t(tectonics::StratigraphicLithology::Conglomerate) << 4)
        | uint32_t(tectonics::StratigraphicGrainClass::FelsicCoarse);
    const uint32_t capCarbId = 0x43000000u | (epoch << 8)
        | (uint32_t(tectonics::StratigraphicLithology::Limestone) << 4)
        | uint32_t(tectonics::StratigraphicGrainClass::Chemical);

    std::vector<double> weights(n, 0.0);
    double totalWeight = 0.0, receivingArea = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double area = grid.area[i];
        if (!(area > 0.0)) continue;
        const double head = hasOcean ? ocean::marineLevelAt(planet.ocean, planet.topography.elevation, i) : ocean::DryWaterLevel;
        const double elev = hasElev ? double(planet.topography.elevation[i]) : 0.0;
        const double depth = (head != ocean::DryWaterLevel && head > elev) ? (head - elev) : 0.0;
        const double w = depth > 0.0 ? (depth <= 500.0 ? 3.0 * area : area) : 0.0;
        if (w > 0.0) { weights[i] = w; totalWeight += w; receivingArea += area; }
    }
    if (!(totalWeight > 0.0)) {
        for (std::size_t i = 0; i < n; ++i) { weights[i] = grid.area[i]; totalWeight += grid.area[i]; receivingArea += grid.area[i]; }
    }
    if (!(totalWeight > 0.0) || !(receivingArea > 0.0)) { planet.state.capCarbonatePulseM = 0.0; return 0.0; }

    const float surfK = float(std::max(150.0, planet.climate.surfaceKelvin));
    if (hasFabric) {
        const bool hasFelsic = planet.crust.felsic.size() == n, hasBasalt = planet.crust.basalt.size() == n;
        for (std::size_t i = 0; i < n; ++i) {
            const double area = grid.area[i];
            if (!(area > 0.0)) continue;
            auto& cell = planet.tectonics.fabric.cells[i];
            const double head = hasOcean ? ocean::marineLevelAt(planet.ocean, planet.topography.elevation, i) : ocean::DryWaterLevel;
            const double elev = hasElev ? double(planet.topography.elevation[i]) : 0.0;
            const double depth = (head != ocean::DryWaterLevel && head > elev) ? (head - elev) : 0.0;
            const bool isSubmerged = depth > 0.0;
            const bool hadIce = (i < planet.ice.occupancyYears.size() && planet.ice.occupancyYears[i] > 0.0f)
                             || (i < planet.ice.thicknessM.size() && planet.ice.thicknessM[i] > 0.0f)
                             || (i < planet.ice.ablationMeltM3Yr.size() && planet.ice.ablationMeltM3Yr[i] > 0.0);
            if (!isSubmerged || depth <= 1500.0 || hadIce || weights[i] > 0.0) {
                const bool hasRecentTill = cell.strataCount > 0 && ((cell.strata[cell.strataCount - 1].unitId >> 24) == 0x47u)
                    && std::abs(planet.time - double(cell.strata[cell.strataCount - 1].depositionAgeYears)) <= 5.0e6;
                if (!hasRecentTill) {
                    const double fV = hasFelsic ? std::max(0.0, planet.crust.felsic[i]) : 0.0;
                    const double bV = hasBasalt ? std::max(0.0, planet.crust.basalt[i]) : 0.0;
                    const double fShare = (fV + bV) > 0.0 ? std::clamp(fV / (fV + bV), 0.0, 1.0) : 0.5;
                    const double iceProxy = (i < planet.ice.occupancyYears.size() ? double(planet.ice.occupancyYears[i]) * 1.0e-5 : 0.0)
                                          + (i < planet.ice.thicknessM.size() ? double(planet.ice.thicknessM[i]) * 2.0e-3 : 0.0);
                    tectonics::StratigraphicUnit till{};
                    till.unitId = tilliteId;
                    till.lithology = tectonics::StratigraphicLithology::Conglomerate;
                    till.grainClass = fShare >= 0.5 ? tectonics::StratigraphicGrainClass::FelsicCoarse : tectonics::StratigraphicGrainClass::BasaltCoarse;
                    till.depositionAgeYears = float(planet.time);
                    till.thicknessM = isSubmerged ? std::clamp(0.4 + 0.5 * iceProxy, 0.4, 8.0) : std::clamp(0.8 + iceProxy, 0.8, 15.0);
                    till.provenanceFelsicShare = float(fShare);
                    till.porosity = 0.32f; till.cementation = 0.25f; till.peakTempK = surfK;
                    till.competence = tectonics::lithologyCompetence(till.lithology, till.cementation, surfK, 0.0f);
                    tectonics::depositStratigraphicUnit(cell, till);
                }
            }
            if (weights[i] > 0.0) {
                const double capThickM = (totalCalciteM3 * (weights[i] / totalWeight)) / area;
                if (capThickM >= 1.0e-4) {
                    tectonics::StratigraphicUnit cap{};
                    cap.unitId = capCarbId;
                    cap.lithology = tectonics::StratigraphicLithology::Limestone;
                    cap.grainClass = tectonics::StratigraphicGrainClass::Chemical;
                    cap.depositionAgeYears = float(planet.time); cap.thicknessM = capThickM;
                    cap.provenanceFelsicShare = 0.0f; cap.porosity = 0.28f; cap.cementation = 0.45f; cap.peakTempK = surfK;
                    cap.competence = tectonics::lithologyCompetence(cap.lithology, cap.cementation, surfK, 0.0f);
                    tectonics::depositStratigraphicUnit(cell, cap);
                }
            }
        }
    }
    const double meanCapM = totalCalciteM3 / receivingArea;
    planet.state.capCarbonatePulseM = meanCapM;
    return meanCapM;
}

} // namespace derivean::planet
