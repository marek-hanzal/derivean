#pragma once

#include "planet/fn/Planet.hpp"
#include "planet/type/WorldSnapshot.hpp"

#include "isostasy/fn/SurfaceElevation.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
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

// Coupled hydro-isostatic flexure <-> standing-water fixed-point closure (Watts 2001, credits/planet.md):
// Tracks actual water loads entering flexure across the reference ocean (seaHead), detached marine pools,
// and freshwater basins (surfaceWaterDepth). Reports `coupledConverged` and `coupledWaterDeltaM`
// separately from inner flexure convergence so exhausted budgets never silently commit.
template <typename SettleFn>
isostasy::FlexureSolveStatus equilibrateElevationAndWater(Planet& planet, profile::StepProfile* prof,
                                                          core::Workers* workers, bool settleNeeded,
                                                          bool fastDrawdownFirst, const SettleFn& settleWater,
                                                          bool skipFirstElevation = false,
                                                          int maxHydroIters = 8) {
    isostasy::FlexureSolveStatus worstStatus{};
    const auto runElevation = [&]() -> bool {
        profile::ScopedTimer timer(prof ? &prof->elevationUs : nullptr);
        const isostasy::FlexureSolveStatus st = isostasy::updateElevation(planetElevationContext(planet), workers);
        worstStatus.iterations += st.iterations;
        if (!std::isfinite(st.relativeResidual) || st.relativeResidual > worstStatus.relativeResidual)
            worstStatus.relativeResidual = st.relativeResidual;
        if (!st.converged) { worstStatus.converged = false; return false; }
        return true;
    };
    if (!settleNeeded || planet.ocean.surfaceWater <= 0.0) {
        if (!skipFirstElevation && !runElevation()) return worstStatus;
        if (settleNeeded) settleWater(fastDrawdownFirst);
        return worstStatus;
    }
    const int budget = std::max(1, maxHydroIters);
    constexpr double HydroTolM = 0.5;
    constexpr double RelaxationOmega = (petrology::AsthenosphereDensity - physics::SeawaterDensity) / petrology::AsthenosphereDensity;
    const auto cellWaterLoad = [&](size_t i, bool& subOut, double& depthOut) -> double {
        subOut = i < planet.ocean.oceanWet.size() && planet.ocean.oceanWet[i] != 0;
        const double elev = double(planet.topography.elevation[i]);
        if (subOut) {
            double head = ocean::marineLevelAt(planet.ocean, planet.topography.elevation, i);
            if (head == ocean::DryWaterLevel) head = planet.ocean.seaLevel;
            depthOut = head != ocean::DryWaterLevel ? std::max(0.0, head - elev) : 0.0;
            return head;
        }
        depthOut = (planet.grid && planet.grid->area.size() == planet.topography.elevation.size())
            ? ocean::surfaceWaterDepth(planet.ocean, planet.grid->area, planet.topography.elevation,
                                       planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, i) : 0.0;
        return depthOut;
    };
    static thread_local std::vector<uint8_t> prevSub;
    static thread_local std::vector<double> prevVal, prevDepth;
    bool coupledOk = false;
    double lastDeltaM = 0.0;
    for (int iter = 0; iter < budget; ++iter) {
        const size_t n = planet.topography.elevation.size();
        const double seaIn = planet.ocean.seaLevel;
        const bool hadOcean = seaIn != ocean::DryWaterLevel && planet.ocean.oceanWet.size() == n;
        prevSub.resize(n); prevVal.resize(n); prevDepth.resize(n);
        for (size_t i = 0; i < n; ++i) {
            bool s = false; double d = 0.0;
            prevVal[i] = cellWaterLoad(i, s, d);
            prevSub[i] = s ? 1u : 0u; prevDepth[i] = d;
        }
        if ((iter > 0 || !skipFirstElevation) && !runElevation()) return worstStatus;
        settleWater(iter == 0 && fastDrawdownFirst);
        const double seaOut = planet.ocean.seaLevel;
        double maxLoadDelta = 0.0;
        for (size_t i = 0; i < n; ++i) {
            bool s = false; double d = 0.0;
            const double curVal = cellWaterLoad(i, s, d);
            const double delta = (prevSub[i] == (s ? 1u : 0u)) ? std::abs(curVal - prevVal[i]) : std::max(prevDepth[i], d);
            if (delta > maxLoadDelta) maxLoadDelta = delta;
        }
        const double seaDelta = (hadOcean && seaOut != ocean::DryWaterLevel) ? std::abs(seaOut - seaIn)
            : ((seaOut == ocean::DryWaterLevel && !hadOcean) ? 0.0 : (HydroTolM + 1.0));
        lastDeltaM = std::max(seaDelta, maxLoadDelta);
        if (lastDeltaM < HydroTolM) { coupledOk = true; break; }
        if (iter + 1 < budget && hadOcean && seaOut != ocean::DryWaterLevel && seaDelta >= HydroTolM)
            planet.ocean.seaLevel = std::fma(RelaxationOmega, seaOut - seaIn, seaIn);
    }
    worstStatus.coupledConverged = coupledOk;
    worstStatus.coupledWaterDeltaM = lastDeltaM;
    return worstStatus;
}

} // namespace derivean::planet
