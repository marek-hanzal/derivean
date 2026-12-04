#include "tectonics/fn/Tectonics.hpp"
#include "petrology/constant/Silicate.hpp"
#include "tectonics/fn/TectonicsInternal.hpp"

#include "core/service/Workers.hpp"
#include "mantle/fn/Mantle.hpp"
#include "petrology/constant/Crust.hpp"
#include "planet/type/Planet.hpp"
#include "spectral/fn/SpectralBasis.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/LidCooling.hpp"

#include <algorithm>
#include <numeric>
#include <vector>

namespace derivean::tectonics {

double slabVolumeAt(const planet::Planet& planet, std::size_t cell) {
    if (planet.tectonics.slabBasalt.empty()) return 0.0;
    const auto& attached = planet.tectonics.slabBasalt[cell];
    return std::accumulate(attached.begin(), attached.end(), 0.0);
}

void projectTectonicFeedbackToMantle(const planet::Planet& planet, double boundaryM,
                                     std::vector<double>& conductance, std::vector<double>& slabCooling,
                                     std::vector<double>* plateVelEast, std::vector<double>* plateVelNorth,
                                     std::vector<double>* crustalHeatFlux, core::Workers* workers) {
    if (!planet.mantleSurfaceSamples || !planet.mantle.basis || !planet.grid) return;
    const auto& samples = *planet.mantleSurfaceSamples;
    const spectral::SpectralBasis& mb = planet.mantle.spectralBasis();
    const bool basisMatches = mb.nLat > 0 && mb.nLon > 0
        && samples.size() == std::size_t(mb.nLat) * std::size_t(mb.nLon)
        && mb.mu.size() == std::size_t(mb.nLat) && mb.cosLat.size() == std::size_t(mb.nLat)
        && mb.sinLon.size() == std::size_t(mb.nLon) && mb.cosLon.size() == std::size_t(mb.nLon);
    const bool wantVel = plateVelEast != nullptr && plateVelNorth != nullptr
        && basisMatches && planet.grid && planet.lid.velocity.size() == std::size_t(planet.grid->cells);
    conductance.resize(samples.size());
    slabCooling.assign(samples.size(), 0.0);
    if (crustalHeatFlux) crustalHeatFlux->assign(samples.size(), 0.0);
    if (wantVel) {
        plateVelEast->assign(samples.size(), 0.0);
        plateVelNorth->assign(samples.size(), 0.0);
    } else {
        if (plateVelEast) plateVelEast->clear();
        if (plateVelNorth) plateVelNorth->clear();
    }

    struct ThermalFeedbackWorkspace {
        std::vector<double> cellCond;
        std::vector<double> cellFlux;
    };
    static thread_local ThermalFeedbackWorkspace tlsFb;
    auto& fb = tlsFb;

    // Precompute per-cell conductance and crustal radiogenic flux once per grid cell.
    const std::size_t nCells = std::size_t(planet.grid->cells);
    const double radFactor = mantle::radiogenicHeatAt(planet.time);
    const bool hasFelsic = !planet.crust.felsic.empty();
    const bool hasSed = !planet.crust.sediment.empty();
    fb.cellCond.resize(nCells);
    if (crustalHeatFlux) fb.cellFlux.resize(nCells);
    const auto buildCellThermal = [&](int begin, int end) {
        const double* __restrict areaPtr = planet.grid->area.data();
        double* __restrict condPtr = fb.cellCond.data();
        double* __restrict fluxPtr = crustalHeatFlux ? fb.cellFlux.data() : nullptr;
        for (int c = begin; c < end; ++c) {
            const std::size_t cell = std::size_t(c);
            const double area = areaPtr[cell];
            const double lidM = std::max(boundaryM, lithosphereDepthAt(planet, cell));
            const double felsicVol = (hasFelsic ? planet.crust.felsic[cell] : 0.0)
                                   + (hasSed ? planet.crust.sediment[cell] : 0.0);
            const double felsicM = area > 0.0 ? std::clamp(felsicVol / area, 0.0, lidM) : 0.0;
            const double rf = felsicM / petrology::FelsicConductivity;
            const double rm = (lidM - felsicM) / petrology::SilicateConductivity;
            const double rLid = rf + rm;
            condPtr[cell] = rLid > 0.0 ? 1.0 / rLid : 0.0;
            if (fluxPtr) {
                const double cellRad = felsicM > 0.0
                    ? crustalRadiogenicProductionWm3(radFactor, cratonShareAt(planet, cell)) : 0.0;
                fluxPtr[cell] = (rLid > 0.0 && felsicM > 0.0) ? (0.5 * rf / rLid) * cellRad * felsicM : 0.0;
            }
        }
    };
    if (workers && int(nCells) >= 2048) workers->parallelFor(int(nCells), buildCellThermal, 512);
    else buildCellThermal(0, int(nCells));

    const auto projectSamples = [&](int begin, int end) {
        const double* __restrict condPtr = fb.cellCond.data();
        const double* __restrict fluxPtr = crustalHeatFlux ? fb.cellFlux.data() : nullptr;
        for (int si = begin; si < end; ++si) {
            const std::size_t i = std::size_t(si);
            const grid::TriangleSample& sample = samples[i];
            const auto [a, b, c] = sample.v;
            const double ca = condPtr[std::size_t(a)], cb = condPtr[std::size_t(b)], cc = condPtr[std::size_t(c)];
            conductance[i] = ca + sample.w[1] * (cb - ca) + sample.w[2] * (cc - ca);
            if (crustalHeatFlux) {
                const double ra = fluxPtr[std::size_t(a)], rb = fluxPtr[std::size_t(b)], rc = fluxPtr[std::size_t(c)];
                (*crustalHeatFlux)[i] = ra + sample.w[1] * (rb - ra) + sample.w[2] * (rc - ra);
            }
            if (wantVel) {
                const geometry::Vec3 vel = planet.lid.velocity[std::size_t(a)] * sample.w[0]
                                         + planet.lid.velocity[std::size_t(b)] * sample.w[1]
                                         + planet.lid.velocity[std::size_t(c)] * sample.w[2];
                const int j = si / mb.nLon;
                const int lonIdx = si - j * mb.nLon;
                const double sinLat = mb.mu[std::size_t(j)], cosLat = mb.cosLat[std::size_t(j)];
                const double sinLon = mb.sinLon[std::size_t(lonIdx)], cosLon = mb.cosLon[std::size_t(lonIdx)];
                const geometry::Vec3 east{-sinLon, cosLon, 0.0};
                const geometry::Vec3 north{-sinLat * cosLon, -sinLat * sinLon, cosLat};
                (*plateVelEast)[i] = dot(vel, east);
                (*plateVelNorth)[i] = dot(vel, north);
            }
        }
    };
    if (workers && int(samples.size()) >= 1024) workers->parallelFor(int(samples.size()), projectSamples, 256);
    else projectSamples(0, int(samples.size()));

    if (basisMatches && planet.grid && !planet.tectonics.slabBasalt.empty())
        depositSlabCoolingToMantle(planet, slabCooling);
}

} // namespace derivean::tectonics
