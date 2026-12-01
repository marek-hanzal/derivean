#include "sphere/fn/SphereTectonics.hpp"

#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereCrust.hpp"
#include "sphere/fn/SphereProfile.hpp"
#include "sphere/fn/SphereRheology.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::sim {

double slabVolumeAt(const SpherePlanet& planet, std::size_t cell) {
    if (planet.tectonics.slabBasalt.empty()) return 0.0;
    const auto& attached = planet.tectonics.slabBasalt[cell];
    return std::accumulate(attached.begin(), attached.end(), 0.0);
}

void projectTectonicFeedbackToMantle(const SpherePlanet& planet, double boundaryM,
                                    std::vector<double>& conductance, std::vector<double>& slabCooling,
                                    std::vector<double>* plateVelEast, std::vector<double>* plateVelNorth) {
    const auto& samples = planet.mantleSurfaceSamples;
    const SpectralBasis& mb = planet.mantle.basis;
    const bool basisMatches = mb.nLat > 0 && mb.nLon > 0
        && samples.size() == size_t(mb.nLat) * size_t(mb.nLon)
        && mb.mu.size() == size_t(mb.nLat) && mb.cosLat.size() == size_t(mb.nLat)
        && mb.sinLon.size() == size_t(mb.nLon) && mb.cosLon.size() == size_t(mb.nLon);
    const bool wantVel = plateVelEast != nullptr && plateVelNorth != nullptr
        && basisMatches && planet.grid && planet.velocity.size() == size_t(planet.grid->cells);
    conductance.resize(samples.size());
    slabCooling.assign(samples.size(), 0.0);
    if (wantVel) {
        plateVelEast->assign(samples.size(), 0.0);
        plateVelNorth->assign(samples.size(), 0.0);
    } else {
        if (plateVelEast) plateVelEast->clear();
        if (plateVelNorth) plateVelNorth->clear();
    }
    const auto localConductance = [&](size_t cell) {
        return SilicateConductivity / std::max(boundaryM, lithosphereDepthAt(planet, cell));
    };
    for (size_t i = 0; i < samples.size(); ++i) {
        const TriangleSample& sample = samples[i];
        // Each corner is a parallel heat path. Interpolate conductance so
        // a thin part of the lid can still carry heat beside a thick one.
        const auto [a, b, c] = sample.v;
        const double base = localConductance(a);
        conductance[i] = base + sample.w[1] * (localConductance(b) - base)
                              + sample.w[2] * (localConductance(c) - base);
        Vec3 vel{};
        for (int k = 0; k < 3; ++k) {
            const size_t cell = size_t(sample.v[k]);
            const double area = planet.grid->area[cell];
            slabCooling[i] += sample.w[k] * std::min(1.0, slabVolumeAt(planet, cell) / (area * 12'000.0));
            if (wantVel) vel = vel + planet.velocity[cell] * sample.w[k];
        }
        if (wantVel) {
            const int j = int(i) / mb.nLon;
            const int lonIdx = int(i) - j * mb.nLon;
            const double sinLat = mb.mu[size_t(j)], cosLat = mb.cosLat[size_t(j)];
            const double sinLon = mb.sinLon[size_t(lonIdx)], cosLon = mb.cosLon[size_t(lonIdx)];
            const Vec3 east{-sinLon, cosLon, 0.0};
            const Vec3 north{-sinLat * cosLon, -sinLat * sinLon, cosLat};
            (*plateVelEast)[i] = dot(vel, east);
            (*plateVelNorth)[i] = dot(vel, north);
        }
    }
}

void stepSphereTectonics(SpherePlanet& planet, double dtYears, LidHeat lidHeat, Workers* workers) {
    SphereProfile* prof = activeSphereProfile();
    LidFlow flow;
    {
        ScopedSphereTimer timer(prof ? &prof->rheologyUs : nullptr);
        flow = solveSphereRheology(planet, dtYears, lidHeat, workers);
    }
    planet.tectonics.nucleated = planet.state.lithosphereM > 0.0;
    if (dtYears <= 0.0) return;
    remeltOpenCrust(planet);
    if (!planet.tectonics.nucleated) {
        planet.tectonics.slabPullMass.clear();
        if (!planet.tectonics.underthrust.empty()) {
            ScopedSphereTimer timer(prof ? &prof->subductionUs : nullptr);
            planet.tectonics.arcSupply = subductSphereCrust(planet, dtYears, workers, {}, flow.openedCells);
        }
        return;
    }
    // Couple subduction withdrawal and finite-volume crust transport in substeps
    // whenever trench/plate outflow exceeds 0.7 cell areas so trench donor cells
    // are replenished continuously instead of gutted into 1-cell depletion pits.
    const IcoGrid& grid = *planet.grid;
    double maxOutflowFrac = 0.0;
    for (int i = 0; i < grid.cells; ++i) {
        double out = 0.0;
        const uint8_t deg = grid.degree[size_t(i)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int e = grid.cellEdges[size_t(i)][k];
            const double outward = grid.edges[size_t(e)].left == i ? flow.flux[size_t(e)] : -flow.flux[size_t(e)];
            if (outward > 0.0) out += outward;
        }
        maxOutflowFrac = std::max(maxOutflowFrac, out * dtYears / grid.area[size_t(i)]);
    }
    const int substeps = std::isfinite(maxOutflowFrac)
        ? std::clamp(int(std::ceil(maxOutflowFrac / 0.7)), 1, 6) : 6;
    const double subDt = dtYears / double(substeps);
    std::vector<ArcSupply> totalArc(size_t(grid.cells));
    std::vector<double> flux(flow.flux.size());
    for (int s = 0; s < substeps; ++s) {
        std::copy(flow.flux.begin(), flow.flux.end(), flux.begin());
        std::vector<ArcSupply> stepArc;
        {
            ScopedSphereTimer timer(prof ? &prof->subductionUs : nullptr);
            stepArc = subductSphereCrust(planet, subDt, workers, flow.compression, flow.openedCells, flux,
                                         flow.localizedClosing);
        }
        for (size_t i = 0; i < totalArc.size(); ++i) {
            totalArc[i].basalt += stepArc[i].basalt;
            totalArc[i].water += stepArc[i].water;
        }
        {
            ScopedSphereTimer timer(prof ? &prof->crustTransportUs : nullptr);
            moveSphereCrust(planet, flux, subDt, workers);
        }
    }
    planet.tectonics.arcSupply = std::move(totalArc);
    {
        ScopedSphereTimer timer(prof ? &prof->crustExchangeUs : nullptr);
        exchangeSphereCrust(planet, dtYears, workers);
    }
}

} // namespace derivean::sim
