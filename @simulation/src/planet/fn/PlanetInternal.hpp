#pragma once

#include "planet/fn/Planet.hpp"

#include "isostasy/fn/SurfaceElevation.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "profile/fn/StepProfile.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::spectral { struct SpectralWorkspace; }
namespace derivean::tectonics { struct TectonicsScratch; }

namespace derivean::planet {

struct MantleFeedbackScratch {
    std::vector<double> conductance, slabCooling, plateVelEast, plateVelNorth, crustalHeatFlux;
};

void publishSurfaceInternal(Planet& planet, core::Workers* workers);

void applySurfaceStratigraphyStep(Planet& planet, std::span<const tectonics::SurfaceExchange> stepExchange,
                                  double dtYears);

void runGeologicalStep(Planet& planet, double dtYears, core::Workers* workers,
                       tectonics::TectonicsScratch* tectonicsScratch, spectral::SpectralWorkspace* spectralWs,
                       MantleFeedbackScratch& feedback);

// Computes and caches `planet.nextStepYears` from committed state if a step could trigger by `targetYears`.
// Returns 0.0 when no step can trigger by `targetYears`.
double ensureNextGeologyStepYears(Planet& planet, double targetYears, core::Workers* workers);

// Commits a single geological step of length `planet.nextStepYears`, synchronizing rotation clock
// and optionally publishing derived surface fields. Returns the committed dtYears (0.0 if none).
double commitSingleGeologyStep(Planet& planet, core::Workers* workers, bool publishSurface = true);

bool advanceGeology(Planet& planet, double targetYears, core::Workers* workers,
                    const EvolutionProgressCallback& onProgress = {},
                    const std::atomic<bool>* cancel = nullptr);

// Coupled hydro-isostatic flexure <-> standing-water fixed-point closure (Watts 2001):
// Under fixed ocean volume V, raising the seabed by dz shifts sea level by dS ~ dz, so
// uncoupled flexure at stale seaLevel oscillates with contraction factor -rho_w / (rho_a - rho_w)
// (~ -0.471). Damping seaLevel with omega = (rho_a - rho_w) / rho_a cancels the linear mode
// and converges max(|dS|, |delev|) < 0.5 m in 2-4 passes while always ending on settleWater
// to preserve exact (< 1e-12) water volume conservation.
template <typename SettleFn>
void equilibrateElevationAndWater(Planet& planet, profile::StepProfile* prof, core::Workers* workers,
                                  bool settleNeeded, bool fastDrawdownFirst,
                                  const SettleFn& settleWater, bool skipFirstElevation = false) {
    const auto runElevation = [&] {
        profile::ScopedTimer timer(prof ? &prof->elevationUs : nullptr);
        isostasy::updateElevation(planetElevationContext(planet), workers);
    };
    if (!settleNeeded || planet.ocean.surfaceWater <= 0.0) {
        if (!skipFirstElevation) runElevation();
        if (settleNeeded) settleWater(fastDrawdownFirst);
        return;
    }
    constexpr int MaxHydroIsostaticIters = 4;
    constexpr double HydroTolM = 0.5;
    constexpr double RelaxationOmega = (petrology::AsthenosphereDensity - physics::SeawaterDensity) / petrology::AsthenosphereDensity;
    static thread_local std::vector<uint8_t> prevWet;
    for (int iter = 0; iter < MaxHydroIsostaticIters; ++iter) {
        const double seaIn = planet.ocean.seaLevel;
        const bool hadOcean = seaIn != ocean::DryWaterLevel && planet.ocean.oceanWet.size() == planet.topography.elevation.size();
        prevWet.assign(planet.ocean.oceanWet.begin(), planet.ocean.oceanWet.end());
        if (iter > 0 || !skipFirstElevation) runElevation();
        settleWater(iter == 0 && fastDrawdownFirst);
        const double seaOut = planet.ocean.seaLevel;
        if (seaOut == ocean::DryWaterLevel) break;
        const bool wetSame = (prevWet.size() == planet.ocean.oceanWet.size())
            && std::equal(prevWet.begin(), prevWet.end(), planet.ocean.oceanWet.begin());
        const double seaDelta = hadOcean ? std::abs(seaOut - seaIn) : (HydroTolM + 1.0);
        if (hadOcean && wetSame && seaDelta < HydroTolM) break;
        if (iter + 1 < MaxHydroIsostaticIters && hadOcean && seaDelta >= HydroTolM) {
            planet.ocean.seaLevel = std::fma(RelaxationOmega, seaOut - seaIn, seaIn);
        }
    }
}

} // namespace derivean::planet
