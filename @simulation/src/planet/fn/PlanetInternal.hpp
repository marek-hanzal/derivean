#pragma once

#include "planet/fn/Planet.hpp"
#include "planet/type/WorldSnapshot.hpp"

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
namespace derivean::terrain { struct TerrainColumn; }

namespace derivean::planet {

enum class StratigraphicProducer : uint8_t {
    Fluvial = 0,
    Aeolian = 1,
    Coastal = 2,
};

struct MantleFeedbackScratch {
    std::vector<double> conductance, slabCooling, plateVelEast, plateVelNorth, crustalHeatFlux;
};

struct GeologicalStepAttempt {
    bool ok{true};
    GeologyFailureReason reason{GeologyFailureReason::None};
    double rheologyForceError{};
    double flexureResidual{};
    int crustSubsteps{};
};

void publishSurfaceInternal(Planet& planet, core::Workers* workers, double dtSec = 0.0);

void applySurfaceStratigraphyStep(Planet& planet, std::span<const tectonics::SurfaceExchange> stepExchange,
                                  double dtYears,
                                  StratigraphicProducer producer = StratigraphicProducer::Fluvial);

void measureLidSpeedSummary(Planet& planet) noexcept;

void settlePlanetStandingWater(Planet& planet, profile::StepProfile* prof, core::Workers* workers,
                               bool fastDrawdown);

struct CompiledGeologyPipeline;
struct GeologyObserver;

GeologicalStepAttempt runGeologicalStep(Planet& planet, double dtYears, core::Workers* workers,
                                        tectonics::TectonicsScratch* tectonicsScratch,
                                        spectral::SpectralWorkspace* spectralWs,
                                        MantleFeedbackScratch& feedback,
                                        GeologyFaultKind fault = GeologyFaultKind::None,
                                        const CompiledGeologyPipeline* pipeline = nullptr,
                                        GeologyObserver* observer = nullptr);

// Computes and caches `planet.nextStepYears` from committed state if a step could trigger by `targetYears`.
// Returns 0.0 when no step can trigger by `targetYears`.
double ensureNextGeologyStepYears(Planet& planet, double targetYears, core::Workers* workers);

// Stages a single geological step of explicit length `dtYears` into `stagedOut` without mutating
// `committed`. When `allowRetryHalvings` is false, the exact boundary `dtYears` is enforced.
double stageSingleGeologyStepAtDt(const Planet& committed, double dtYears, bool allowRetryHalvings,
                                  Planet& stagedOut, GeologyStepStatus& statusOut,
                                  core::Workers* workers, bool publishSurface = true);

// Stages a single geological step of length `committed.nextStepYears` into `stagedOut` without
// mutating `committed`, so live callers discover actual `committedDt` (after any dt/2 retry halvings)
// before advancing pre-commit weather. Returns committed dtYears (0.0 on failure).
double stageSingleGeologyStep(const Planet& committed, Planet& stagedOut, GeologyStepStatus& statusOut,
                              core::Workers* workers, bool publishSurface = true);

// Commits a single geological step of length `planet.nextStepYears`, synchronizing rotation clock
// and optionally publishing derived surface fields. Returns the committed dtYears (0.0 if none).
double commitSingleGeologyStep(Planet& planet, core::Workers* workers, bool publishSurface = true);

bool advanceGeology(Planet& planet, double targetYears, core::Workers* workers,
                    const EvolutionProgressCallback& onProgress = {},
                    const std::atomic<bool>* cancel = nullptr,
                    double* committedYearsOut = nullptr);

struct World;
struct StagedVolcanicBaseline;
struct StagedGeologyCommit;

enum class StagedVolcanicSyncResult : uint8_t {
    Unchanged = 0,
    Restaged = 1,
    Failed = 2,
};

void syncGeologyClock(World& world, double refSeconds) noexcept;
double earliestPossibleCommitYears(const Planet& planet, double nominalDtYears) noexcept;
StagedVolcanicBaseline captureStagedVolcanicBaseline(const Planet& planet) noexcept;
StagedVolcanicSyncResult syncStagedGeologyWithLiveVolcanism(
    const Planet& livePlanet, StagedGeologyCommit& staged,
    GeologyStepStatus& failureStatusOut, core::Workers* workers, bool publishSurface);
void refreshWorldVolcanicMaterialSnapshot(World& world);
void adjustTerrainColumnForLiveLakes(const World& world, geometry::Vec3 unitDir,
                                     terrain::TerrainColumn& col) noexcept;

StagedSnapshotBlocks prepareWorldSnapshotBlocks(const Planet& p, uint64_t rev,
                                                const Planet* prevPlanet = nullptr);
void applyWorldSnapshotBlocks(World& world, StagedSnapshotBlocks&& blocks) noexcept;

std::shared_ptr<const std::vector<RiverCrossingContract>> buildPlanetRiverCrossings(const Planet& p, uint64_t rev);
std::shared_ptr<const std::vector<RiverCrossingContract>> buildIntervalMeanRiverCrossings(
    const Planet& prev, const Planet& curr, uint64_t rev,
    std::span<const RiverCrossingContract> currCrossings);

void collectPatchBoundaryRiverCrossings(const grid::IcoGrid& grid,
                                        std::span<const RiverCrossingContract> allCrossings,
                                        geometry::Vec3 center, double cosRad,
                                        std::vector<RiverCrossingContract>& out,
                                        double* netOutflowM3Yr = nullptr);
void collectPatchBoundaryRiverCrossings(const Planet& p, std::span<const RiverCrossingContract> allCrossings,
                                        geometry::Vec3 center, double cosRad,
                                        std::vector<RiverCrossingContract>& out);

// Coupled hydro-isostatic flexure <-> standing-water fixed-point closure (Watts 2001):
// Under fixed ocean volume V, raising the seabed by dz shifts sea level by dS ~ dz, so
// uncoupled flexure at stale seaLevel oscillates with contraction factor -rho_w / (rho_a - rho_w)
// (~ -0.471). Damping seaLevel with omega = (rho_a - rho_w) / rho_a cancels the linear mode
// and converges max(|dS|, |delev|) < 0.5 m in 2-4 passes while always ending on settleWater
// to preserve exact (< 1e-12) water volume conservation.
template <typename SettleFn>
isostasy::FlexureSolveStatus equilibrateElevationAndWater(Planet& planet, profile::StepProfile* prof,
                                                          core::Workers* workers, bool settleNeeded,
                                                          bool fastDrawdownFirst, const SettleFn& settleWater,
                                                          bool skipFirstElevation = false) {
    isostasy::FlexureSolveStatus worstStatus{};
    const auto runElevation = [&]() -> bool {
        profile::ScopedTimer timer(prof ? &prof->elevationUs : nullptr);
        const isostasy::FlexureSolveStatus st = isostasy::updateElevation(planetElevationContext(planet), workers);
        worstStatus.iterations += st.iterations;
        if (!std::isfinite(st.relativeResidual) || st.relativeResidual > worstStatus.relativeResidual)
            worstStatus.relativeResidual = st.relativeResidual;
        if (!st.converged) {
            worstStatus.converged = false;
            return false;
        }
        return true;
    };
    if (!settleNeeded || planet.ocean.surfaceWater <= 0.0) {
        if (!skipFirstElevation && !runElevation()) return worstStatus;
        if (settleNeeded) settleWater(fastDrawdownFirst);
        return worstStatus;
    }
    constexpr int MaxHydroIsostaticIters = 4;
    constexpr double HydroTolM = 0.5;
    constexpr double RelaxationOmega = (petrology::AsthenosphereDensity - physics::SeawaterDensity) / petrology::AsthenosphereDensity;
    static thread_local std::vector<uint8_t> prevWet;
    for (int iter = 0; iter < MaxHydroIsostaticIters; ++iter) {
        const double seaIn = planet.ocean.seaLevel;
        const bool hadOcean = seaIn != ocean::DryWaterLevel && planet.ocean.oceanWet.size() == planet.topography.elevation.size();
        prevWet.assign(planet.ocean.oceanWet.begin(), planet.ocean.oceanWet.end());
        if ((iter > 0 || !skipFirstElevation) && !runElevation()) return worstStatus;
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
    return worstStatus;
}

} // namespace derivean::planet
