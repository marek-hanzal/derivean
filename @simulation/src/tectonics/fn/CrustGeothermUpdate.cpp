#include "tectonics/fn/Crust.hpp"

#include "core/service/Workers.hpp"
#include "petrology/constant/Silicate.hpp"
#include "planet/type/Planet.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/LidCooling.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {

void updateCrustGeotherm(planet::Planet& planet, core::Workers* workers) {
    if (!planet.grid) return;
    const grid::IcoGrid& grid = *planet.grid;
    const std::size_t n = std::size_t(grid.cells);
    planet.crust.geotherm.resize(n);
    planet.crust.digFloor.resize(n);
    const bool hasTemp = planet.climate.temperature.size() == n;
    const bool hasMantleTemp = planet.mantleTemp.size() == n;
    const bool hasFelsic = planet.crust.felsic.size() == n;
    const double radScale = std::max(0.0, planet.mantle.radiogenicHeat);
    const auto compute = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const std::size_t i = std::size_t(c);
            const double hf = hasFelsic ? (planet.crust.felsic[i] / grid.area[i]) : 0.0;
            const double lid = lithosphereDepthAt(planet, i);
            const double surfT = hasTemp ? double(planet.climate.temperature[i]) : planet.climate.surfaceKelvin;
            const double ambientK = planet.state.mantlePotentialKelvin
                + (hasMantleTemp ? double(planet.mantleTemp[i]) : 0.0);
            const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(surfT, ambientK));
            if (!(lid > 0.0) || !(lidBaseK > surfT)) {
                planet.crust.geotherm[i] = 0.05f;
                planet.crust.digFloor[i] = 500.0f;
                continue;
            }
            const double radProd = crustalRadiogenicProductionWm3(radScale, cratonShareAt(planet, i));
            // Derive surface geothermal gradient and brittle-ductile dig floor directly from
            // the unified two-layer conductive geotherm (Jaupart & Mareschal 2015) rather than
            // a hardcoded linear proxy. Creep onset smoothly interpolates wet quartz (623 K)
            // in felsic crust vs dry basalt/olivine (873 K) in mafic crust.
            const double probeM = std::min(1'000.0, 0.25 * lid);
            const double tProbe = conductiveGeothermAt(probeM, lid, hf, surfT, lidBaseK, radProd);
            const double g = std::max(1.0e-3, (tProbe - surfT) / probeM);
            planet.crust.geotherm[i] = float(g);
            const double felsicShare = std::clamp(hf / 12'000.0, 0.0, 1.0);
            const double creepTemp = std::lerp(873.0, 623.0, felsicShare);
            const double bdtM = crustalIsothermDepthM(creepTemp, lid, hf, surfT, lidBaseK, radProd);
            planet.crust.digFloor[i] = float(std::clamp(bdtM, 500.0, 38'000.0));
        }
    };
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, compute, 2048);
    else compute(0, grid.cells);
}

} // namespace derivean::tectonics
