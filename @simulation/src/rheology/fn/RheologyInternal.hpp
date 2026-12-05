#pragma once

#include "core/service/Workers.hpp"
#include "rheology/fn/LidMomentum.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "rheology/fn/Rheology.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::rheology {

struct RheologyWorkspace {
    static constexpr int MaxAnderson = 12;
    static constexpr int GramEntries = MaxAnderson + (MaxAnderson * (MaxAnderson + 1)) / 2;
    LidMomentumWorkspacePtr lidWs;
    std::vector<double> surfaceKelvin;
    std::vector<double> localMantleK;
    std::vector<LidStrain> rates;
    std::vector<geometry::Vec3> basalTarget;
    std::vector<LidColumnStress> columnStress;
    std::vector<double> basalDragScale;
    std::vector<double> cachedLid;
    std::vector<LidStrengthMeta> strengthMeta;
    std::vector<LidStrengthLayers> strengthLayers;
    std::vector<double> lengthSquared, updated;
    std::vector<LidStrain> bestRates;
    std::vector<double> bestLengths;
    std::vector<double> plasticFrac;
    std::vector<double> fabricYieldScale;
    std::vector<float> damageScratch;
    std::vector<uint8_t> damageActive;
    std::vector<std::array<double, MaxAnderson>> aaX;
    std::vector<std::array<double, MaxAnderson>> aaF;
    std::vector<double> aaLogX, aaPrevX, aaPrevF;
    std::vector<uint8_t> aaActive;
    std::vector<std::array<double, GramEntries>> gramBlocks;
    std::vector<double> deltaSqBlocks;
    bool anyContinentalRiftCandidate{false};
};

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

inline geometry::Vec3 parallelTransport(geometry::Vec3 v, geometry::Vec3 from, geometry::Vec3 to) {
    return v - (from + to) * (dot(v, to) / (1.0 + dot(from, to)));
}

inline double extensionShareFor(const LidStrain& r) {
    return andersonExtensionShare(r.divergence, r.strain);
}

template <class Work>
inline void forRheologyCells(int n, core::Workers* workers, const Work& fn) {
    if (workers && n >= 2048) workers->parallelFor(n, fn, 512);
    else fn(0, n);
}

struct AndersonState {
    int count{0};
    std::array<int, RheologyWorkspace::MaxAnderson> order{0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11};
    uint16_t dirtyMask{0};

    void reset() {
        count = 0;
        for (int i = 0; i < RheologyWorkspace::MaxAnderson; ++i) order[std::size_t(i)] = i;
        dirtyMask = 0;
    }
};

void prepareColumnsAndProfiles(const RheologyContext& ctx, double dtYears,
                               core::Workers* workers, RheologyWorkspace& ws);

double applyAndersonStepTeam(int n, int blocks, int pass, double error, double prevError,
                             int passesSinceBest, std::span<const float> cellErrorSq,
                             AndersonState& aa, const double* curLen, double* nextLen,
                             RheologyWorkspace& ws, int tid, int teamSize,
                             core::Workers::TeamBarrier& barrier);

bool runNewtonGmresFallback(const RheologyContext& ctx, const LidMomentumGeometry& geometry,
                            const LidMomentumForcing& forcing, core::Workers* workers,
                            core::Workers* workPool, RheologyWorkspace& ws,
                            double& bestError, bool& hasSavedBest);

bool runAndersonPicard(const RheologyContext& ctx, const LidMomentumGeometry& geometry,
                       const LidMomentumForcing& forcing, core::Workers* workers, RheologyWorkspace& ws);

void updateFabricYieldScaleRange(const RheologyContext& ctx, const LidMomentumGeometry& geometry,
                                 RheologyWorkspace& ws, int begin, int end);

void updateFabricYieldScale(const RheologyContext& ctx, const LidMomentumGeometry& geometry,
                            core::Workers* workers, RheologyWorkspace& ws);

void updateDamageAndRates(const RheologyContext& ctx, double dtYears, core::Workers* workers, RheologyWorkspace& ws);

void projectEdgeFluxAndContact(const RheologyContext& ctx, const LidMomentumGeometry& geometry,
                               core::Workers* workers, RheologyWorkspace& ws, LidFlow& flow,
                               bool reuseCachedState);

} // namespace derivean::rheology
