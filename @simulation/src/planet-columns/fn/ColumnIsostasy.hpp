#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnGeotherm.hpp"
#include "planet-columns/schema/BedrockElevationRefreshHook.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::planetColumns {

// Recomputes basalt/felsic thicknesses and exact Airy + Pratt isostatic elevation (zero solid-angle mean), explicitly
// resetting flexuralDeflectionMeters to 0.0 (use for t = 0 initialization or immediately before evolveColumnFlexure).
void computeColumnIsostasy(PlanetColumns& columns, core::WorkQueue* workQueue = nullptr) noexcept;

// Recomputes basalt/felsic thicknesses and exact Airy + Pratt isostatic equilibrium elevation while preserving active
// flexuralDeflectionMeters intact on top of the zero-mean unflexed equilibrium surface.
void refreshColumnIsostasyPreservingFlexure(PlanetColumns& columns, core::WorkQueue* workQueue = nullptr) noexcept;

// Recomputes basaltThicknessMeters and felsicThicknessMeters from current crustal masses without disturbing committed
// elevationMeters or flexuralDeflectionMeters.
void refreshColumnCrustalThicknesses(PlanetColumns& columns, core::WorkQueue* workQueue = nullptr) noexcept;

// Refreshes crustal thicknesses and bedrock elevation through an optional caller-supplied hook (e.g. quasi-static
// asthenospheric relaxation during short substeps), defaulting to flexure-preserving Airy + Pratt isostasy.
inline void invokeBedrockElevationRefresh(PlanetColumns& columns, core::WorkQueue* workQueue,
                                          const BedrockElevationRefreshHook* refreshHook = nullptr) noexcept {
    if (refreshHook != nullptr && refreshHook->refreshFunction != nullptr) {
        refreshHook->refreshFunction(columns, workQueue, refreshHook->context);
    } else {
        refreshColumnIsostasyPreservingFlexure(columns, workQueue);
    }
}

// Unit-agnostic C-infinity smooth softplus excess above a threshold:
//   softplus(x, s) = s * log(1 + exp(x / s)) with x = value - threshold and s = transitionScale,
// strictly smooth and >= 0 everywhere (reduces to max(0, value - threshold) when transitionScale <= 0).
[[nodiscard]] inline double smoothExcessAboveThreshold(double value, double threshold,
                                                       double transitionScale) noexcept {
    const double difference = value - threshold;
    if (!(transitionScale > 0.0)) {
        return std::max(0.0, difference);
    }
    const double scaled = difference / transitionScale;
    if (scaled > 30.0) {
        return difference;
    }
    if (scaled < -30.0) {
        return 0.0;
    }
    return transitionScale * std::log1p(std::exp(scaled));
}

// Effective chemically depleted sub-Moho cratonic keel depth strictly bounded inside [H_crust, H_L] so isostatic
// elevation and lithospheric GPE share an identical Jordan (1978) sub-Moho keel geometry.
[[nodiscard]] inline double computeEffectiveSubMohoKeelDepthMeters(double cratonicKeelThicknessMeters,
                                                                   double lithosphereThicknessMeters,
                                                                   double crustThicknessMeters) noexcept {
    return std::min(std::max(0.0, cratonicKeelThicknessMeters),
                    std::max(0.0, lithosphereThicknessMeters - std::max(0.0, crustThicknessMeters)));
}

// Coupled continental conductive + radiogenic brittle upper-crust lid thickness [m] and Anderson (1905) / Byerlee
// (1978) / Molnar & Lyon-Caen (1988) integrated normal-faulting lithospheric support force F_support [N/m] down to the
// quartz brittle-ductile transition (623 K; Kohlstedt, Evans & Mackwell 1995; Jaupart & Mareschal 2003).
struct ContinentalBrittleSupport {
    double brittleCrustThicknessMeters = 0.0;
    double integratedSupportForceNewtonsPerMeter = 0.0;
};

[[nodiscard]] ContinentalBrittleSupport computeContinentalBrittleSupportForThickness(const PlanetColumns& columns,
                                                                                     std::uint32_t columnIndex,
                                                                                     double felsicThickness) noexcept;

[[nodiscard]] ContinentalBrittleSupport computeContinentalBrittleSupport(const PlanetColumns& columns,
                                                                         std::uint32_t columnIndex) noexcept;

// Total integrated continental lithospheric normal-faulting support force F_lith [N/m] combining the upper-crust
// quartz brittle lid (623 K BDT; Molnar & Lyon-Caen 1988) with the cold dry sub-Moho cratonic olivine lid down to the
// 973 K olivine brittle-ductile transition capped by the 300 MPa Peierls plasticity limit (Kohlstedt, Evans & Mackwell
// 1995; Burov & Diament 1995). Cold mature 30-40 km cratons remain intact at passive margins without oozing into
// abyssal oceans, while hot thickened 50-60 km orogens (T_Moho > 973 K) lose sub-Moho support and collapse naturally.
[[nodiscard]] double computeContinentalLithosphereSupportForThicknesses(const PlanetColumns& columns,
                                                                        std::uint32_t columnIndex,
                                                                        double basaltThickness,
                                                                        double felsicThickness) noexcept;

[[nodiscard]] double computeContinentalLithosphereSupportNewtonsPerMeter(const PlanetColumns& columns,
                                                                         std::uint32_t columnIndex) noexcept;

// Exact conservative depth-integrated lithospheric Gravitational Potential Energy U_GPE [N/m] integrated across the
// load-bearing lithospheric column [0, H_L] relative to compensation depth Z_c (Turcotte & Schubert 2014 Ch. 6 Eq.
// 6.382; Artyushkov 1973; Fleitout & Froidevaux 1982; Jordan 1978).
struct ColumnLithosphericGpeComponents {
    double plumeGpeNewtonsPerMeter = 0.0;
    double crustAndLidGpeNewtonsPerMeter = 0.0;
    double continentalSupportForceNewtonsPerMeter = 0.0;
};

// Pure conservative decomposition U_GPE = plumeGpe + crustAndLidGpe paired with the column's Molnar & Lyon-Caen (1988)
// integrated lithospheric support force F_lith [N/m].
[[nodiscard]] ColumnLithosphericGpeComponents computeColumnLithosphericGpeComponents(
    const PlanetColumns& columns, std::uint32_t columnIndex, double referenceMantleTemperatureKelvin) noexcept;

[[nodiscard]] double computeColumnLithosphericGpeNewtonsPerMeter(const PlanetColumns& columns,
                                                                 std::uint32_t columnIndex,
                                                                 double referenceMantleTemperatureKelvin) noexcept;

// Consistent crustal thickness stiffness H_b * (dU_GPE/dH_b) + H_f * (dU_GPE/dH_f) [N/m] for Kaus, Muhlhaus & May
// (2010, PEPI) implicit free-surface/GPE stabilization of the thin-viscous-sheet velocity solve.
[[nodiscard]] double computeColumnCrustalGpeStiffnessNewtonsPerMeter(const PlanetColumns& columns,
                                                                     std::uint32_t columnIndex) noexcept;

} // namespace derivean::simulation::planetColumns
