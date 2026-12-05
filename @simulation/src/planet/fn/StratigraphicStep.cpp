#include "planet/fn/PlanetInternal.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::planet {
namespace {

constexpr double StratigraphicEpisodeYears = 25.0e6;
constexpr double StratigraphicIdResolutionYears = 1.0e5; // 100 kyr -> 16-bit epoch covers > 6.5 Ga without wrap
constexpr double PhoticCarbonateDepthM = 200.0;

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
                                  double /*dtYears*/) {
    if (!planet.grid) return;
    const auto& grid = *planet.grid;
    const std::size_t n = stepExchange.size();
    const bool hasFabric = planet.tectonics.fabric.cells.size() == n;
    const bool hasBudget = planet.hydrology.sedimentBudgetM3.size() == n;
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
        const double waterDepthM = submerged ? (head - elev) : 0.0;
        const double latAbs = std::abs(grid.centre[i].z);

        // Couple directly to #60's (composition x grain-size) SedimentClassBudget when available;
        // when absent (e.g. offshore marine mouths or aeolian/hillslope deposits), infer grain class
        // from depositional environment rather than equating felsic provenance with coarse sand.
        const bool felsicDom = depFelsicM3 >= depBasaltM3;
        tectonics::StratigraphicGrainClass grain = submerged
            ? (felsicDom ? tectonics::StratigraphicGrainClass::FelsicFine
                         : tectonics::StratigraphicGrainClass::BasaltFine)
            : (felsicDom ? tectonics::StratigraphicGrainClass::FelsicCoarse
                         : tectonics::StratigraphicGrainClass::BasaltCoarse);
        double coarseShare = submerged ? 0.15 : 0.65;
        if (hasBudget) {
            const auto& b = planet.hydrology.sedimentBudgetM3[i].volumeM3;
            const double bTot = b[0] + b[1] + b[2] + b[3];
            if (bTot > 0.0) {
                std::size_t bestClass = 0;
                for (std::size_t c = 1; c < 4; ++c) if (b[c] > b[bestClass]) bestClass = c;
                grain = tectonics::StratigraphicGrainClass(bestClass);
                coarseShare = (b[0] + b[2]) / bTot;
            }
        }

        tectonics::StratigraphicLithology lith = tectonics::StratigraphicLithology::Mudstone;
        if (submerged && waterDepthM <= PhoticCarbonateDepthM && latAbs < 0.55 && coarseShare < 0.35) {
            lith = tectonics::StratigraphicLithology::Limestone;
            grain = tectonics::StratigraphicGrainClass::Chemical;
        } else if (cell.regime == tectonics::TectonicRegime::ActiveRift && !submerged && coarseShare < 0.25) {
            lith = tectonics::StratigraphicLithology::Evaporite;
            grain = tectonics::StratigraphicGrainClass::Chemical;
        } else if (grain == tectonics::StratigraphicGrainClass::FelsicCoarse) {
            lith = (cell.regime == tectonics::TectonicRegime::CollisionalOrogen && depM > 5.0)
                ? tectonics::StratigraphicLithology::Conglomerate
                : tectonics::StratigraphicLithology::Sandstone;
        } else if (grain == tectonics::StratigraphicGrainClass::BasaltCoarse) {
            lith = tectonics::StratigraphicLithology::Sandstone;
        } else {
            lith = tectonics::StratigraphicLithology::Mudstone;
        }

        tectonics::StratigraphicUnit unit{};
        unit.unitId = regionalUnitId(cell, planet.time, lith, grain);
        unit.lithology = lith;
        unit.grainClass = grain;
        unit.depositionAgeYears = float(planet.time);
        unit.thicknessM = float(depM);
        unit.provenanceFelsicShare = float(std::clamp(depFelsicM3 / depM3, 0.0, 1.0));
        unit.porosity = (lith == tectonics::StratigraphicLithology::Sandstone
                         || lith == tectonics::StratigraphicLithology::Conglomerate) ? 0.45f
                      : (lith == tectonics::StratigraphicLithology::Limestone) ? 0.42f : 0.54f;
        unit.cementation = 0.20f;
        unit.competence = tectonics::lithologyCompetence(lith, unit.cementation, float(planet.climate.surfaceKelvin), 0.0f);
        unit.peakTempK = float(std::max(150.0, planet.climate.surfaceKelvin));
        tectonics::depositStratigraphicUnit(cell, unit);
    }
}

} // namespace derivean::planet
