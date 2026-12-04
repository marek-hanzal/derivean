#include "tectonics/fn/Crust.hpp"

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "petrology/constant/Silicate.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {

void updateCrustGeotherm(const CrustGeothermInput& in, core::Workers* workers) {
    if (!in.grid) return;
    const grid::IcoGrid& grid = *in.grid;
    const std::size_t n = std::size_t(grid.cells);
    in.crust.geotherm.resize(n);
    in.crust.digFloor.resize(n);
    const bool hasTemp = in.temperature.size() == n;
    const bool hasMantleTemp = in.mantleTemp.size() == n;
    const bool hasFelsic = in.crust.felsic.size() == n;
    const double radScale = std::max(0.0, in.radiogenicHeat);
    const auto compute = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const std::size_t i = std::size_t(c);
            const double hf = hasFelsic ? (in.crust.felsic[i] / grid.area[i]) : 0.0;
            const double lid = lithosphereDepthAt(in.lid, in.lithosphereM, i);
            const double surfT = hasTemp ? double(in.temperature[i]) : in.surfaceKelvin;
            const double ambientK = in.mantlePotentialKelvin
                + (hasMantleTemp ? double(in.mantleTemp[i]) : 0.0);
            const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(surfT, ambientK));
            if (!(lid > 0.0) || !(lidBaseK > surfT)) {
                in.crust.geotherm[i] = 0.05f;
                in.crust.digFloor[i] = 500.0f;
                continue;
            }
            const double radProd = crustalRadiogenicProductionWm3(radScale, cratonShareAt(in.crust, i));
            // Derive surface geothermal gradient and brittle-ductile dig floor directly from
            // the unified two-layer conductive geotherm (Jaupart & Mareschal 2015) rather than
            // a hardcoded linear proxy. Creep onset smoothly interpolates wet quartz (623 K)
            // in felsic crust vs dry basalt/olivine (873 K) in mafic crust.
            const double probeM = std::min(1'000.0, 0.25 * lid);
            const double tProbe = conductiveGeothermAt(probeM, lid, hf, surfT, lidBaseK, radProd);
            const double g = std::max(1.0e-3, (tProbe - surfT) / probeM);
            in.crust.geotherm[i] = float(g);
            const double felsicShare = std::clamp(hf / 12'000.0, 0.0, 1.0);
            const double creepTemp = std::lerp(873.0, 623.0, felsicShare);
            const double bdtM = crustalIsothermDepthM(creepTemp, lid, hf, surfT, lidBaseK, radProd);
            in.crust.digFloor[i] = float(std::clamp(bdtM, 500.0, 38'000.0));
        }
    };
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, compute, 2048);
    else compute(0, grid.cells);
}

} // namespace derivean::tectonics
