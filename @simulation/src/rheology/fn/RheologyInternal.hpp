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
    static constexpr int MaxAnderson = 6;
    static constexpr int GramEntries = MaxAnderson + (MaxAnderson * (MaxAnderson + 1)) / 2;
    LidMomentumWorkspacePtr lidWs;
    std::vector<double> surfaceKelvin;
    std::vector<double> localMantleK;
    std::vector<LidStrain> rates;
    std::vector<geometry::Vec3> basalTarget;
    std::vector<LidColumnStress> columnStress;
    std::vector<geometry::Vec3> slabPull;
    std::vector<double> basalDragScale;
    std::vector<double> passiveDragScale;
    std::vector<double> triCompliance;
    std::vector<double> donorStressGuide;
    std::vector<double> cachedLid;
    std::vector<LidStrengthMeta> strengthMeta;
    std::vector<LidStrengthLayers> strengthLayers;
    std::vector<double> lengthSquared, updated;
    std::vector<LidStrain> bestRates;
    std::vector<double> bestLengths;
    std::vector<double> plasticFrac;
    std::vector<float> damageScratch;
    std::vector<uint8_t> damageActive;
    std::vector<std::array<float, MaxAnderson>> aaX;
    std::vector<std::array<float, MaxAnderson>> aaF;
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
    if (!(r.strain > 1.0e-18)) return 0.5;
    return std::clamp(0.5 + 0.5 * (r.divergence / r.strain), 0.0, 1.0);
}

template <class Work>
inline void forRheologyCells(int n, core::Workers* workers, const Work& fn) {
    if (workers && n >= 2048) workers->parallelFor(n, fn, 512);
    else fn(0, n);
}

double effectiveColumnFriction(const planet::Planet& planet, std::size_t cell,
                               bool planetHasOcean, bool hasElevation, bool hasAltered);

void prepareColumnsAndProfiles(planet::Planet& planet, double dtYears, tectonics::LidHeat lidHeat,
                               core::Workers* workers, LidFlow& flow, RheologyWorkspace& ws,
                               SlabForcingFn slabForcing);

double applyAndersonStep(int n, int blocks, int pass, double error, double prevError,
                         int& aaCount, std::array<int, RheologyWorkspace::MaxAnderson>& aaOrder,
                         core::Workers* workers, core::Workers* workPool, RheologyWorkspace& ws);

bool runAndersonPicard(planet::Planet& planet, const LidMomentumGeometry& geometry,
                       const LidMomentumForcing& forcing, core::Workers* workers, RheologyWorkspace& ws);

void updateDamageAndRates(planet::Planet& planet, double dtYears, core::Workers* workers, RheologyWorkspace& ws);

void projectEdgeFluxAndContact(const planet::Planet& planet, const LidMomentumGeometry& geometry,
                               core::Workers* workers, RheologyWorkspace& ws, LidFlow& flow,
                               bool reuseCachedState);

} // namespace derivean::rheology
