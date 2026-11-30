#include "sphere/fn/SphereTectonics.hpp"

#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereCrust.hpp"
#include "sphere/fn/SphereProfile.hpp"
#include "sphere/fn/SphereRheology.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <numeric>

namespace derivean::sim {

double slabVolumeAt(const SpherePlanet& planet, std::size_t cell) {
    if (planet.tectonics.slabBasalt.empty()) return 0.0;
    const auto& attached = planet.tectonics.slabBasalt[cell];
    return std::accumulate(attached.begin(), attached.end(), 0.0);
}

void projectTectonicFeedbackToMantle(const SpherePlanet& planet, double boundaryM,
                                    std::vector<double>& conductance, std::vector<double>& slabCooling) {
    const auto& samples = planet.mantleSurfaceSamples;
    conductance.resize(samples.size());
    slabCooling.assign(samples.size(), 0.0);
    const auto localConductance = [&](size_t cell) {
        return SilicateConductivity / (boundaryM + lithosphereDepthAt(planet, cell));
    };
    for (size_t i = 0; i < samples.size(); ++i) {
        const TriangleSample& sample = samples[i];
        // Each corner is a parallel heat path. Interpolate conductance so
        // a thin part of the lid can still carry heat beside a thick one.
        const auto [a, b, c] = sample.v;
        const double base = localConductance(a);
        conductance[i] = base + sample.w[1] * (localConductance(b) - base)
                              + sample.w[2] * (localConductance(c) - base);
        for (int k = 0; k < 3; ++k) {
            const size_t cell = size_t(sample.v[k]);
            const double area = planet.grid->area[cell];
            slabCooling[i] += sample.w[k] * std::min(1.0, slabVolumeAt(planet, cell) / (area * 12'000.0));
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
    // A sinking plate takes its rock out of the surface flow at the contact.
    // Deduct accepted subduction from edge flux so oceanic crust dives into the
    // mantle rather than simultaneously piling onto the overriding plate.
    auto flux = flow.flux;
    {
        ScopedSphereTimer timer(prof ? &prof->subductionUs : nullptr);
        planet.tectonics.arcSupply = subductSphereCrust(planet, dtYears, workers, flow.compression, flow.openedCells, flux);
    }
    {
        ScopedSphereTimer timer(prof ? &prof->crustTransportUs : nullptr);
        moveSphereCrust(planet, flux, dtYears, workers);
    }
    {
        ScopedSphereTimer timer(prof ? &prof->crustExchangeUs : nullptr);
        exchangeSphereCrust(planet, dtYears, workers);
    }
}

} // namespace derivean::sim
