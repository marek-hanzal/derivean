#pragma once

#include "crust-evolution/schema/CrustColumnStratigraphy.hpp"
#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "planetary-isostasy/constant/PlanetaryIsostasyConstants.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"
#include "tectonic-plates/schema/TectonicPlateCellState.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <span>
#include <vector>

namespace derivean::simulation::planetaryIsostasy {

// Depth to the ductile elastic cutoff isotherm (550 C = 823.15 K) within a linear conductive lithospheric geotherm
// T(z) = T_surface + (T_mantle - T_surface) * (z / H_lith) (Bodine, Steckler & Watts 1981; Watts 2001; Turcotte &
// Schubert 2014 Ch. 3 §3.17). Strictly C0 continuous for conductive geotherms (T_surface < T_mantle); at or above
// T_surface = 823.15 K (including the degenerate isothermal step T_surface = T_mantle = 823.15 K), the zero-rigidity
// limit T_e = 0 m is taken cleanly.
[[nodiscard]] inline double computeEffectiveElasticLithosphereThicknessMeters(
    double surfaceTemperatureKelvin, double mantlePotentialTemperatureKelvin,
    double totalLithosphereThicknessMeters) noexcept {
    if (!std::isfinite(totalLithosphereThicknessMeters) || totalLithosphereThicknessMeters <= 0.0 ||
        !std::isfinite(surfaceTemperatureKelvin) || !std::isfinite(mantlePotentialTemperatureKelvin) ||
        surfaceTemperatureKelvin >= lithosphereElasticIsothermKelvin) {
        return 0.0;
    }
    if (mantlePotentialTemperatureKelvin <= lithosphereElasticIsothermKelvin) {
        return totalLithosphereThicknessMeters;
    }
    const double elasticDepthFraction = (lithosphereElasticIsothermKelvin - surfaceTemperatureKelvin) /
                                        (mantlePotentialTemperatureKelvin - surfaceTemperatureKelvin);
    return totalLithosphereThicknessMeters * std::clamp(elasticDepthFraction, 0.0, 1.0);
}

// Thin elastic plate flexural rigidity D = E * T_e^3 / (12 * (1 - nu^2)) [N*m] (Turcotte & Schubert 2014 Ch. 3 §3.10).
[[nodiscard]] inline double computeFlexuralRigidityNewtonMeters(double effectiveElasticThicknessMeters) noexcept {
    if (!std::isfinite(effectiveElasticThicknessMeters) || effectiveElasticThicknessMeters <= 0.0) {
        return 0.0;
    }
    constexpr double flexuralRigidityCoefficientPascals =
        lithosphereYoungsModulusPascals / (12.0 * (1.0 - lithospherePoissonsRatio * lithospherePoissonsRatio));
    return flexuralRigidityCoefficientPascals * effectiveElasticThicknessMeters * effectiveElasticThicknessMeters *
           effectiveElasticThicknessMeters;
}

// Self-consistent thin elastic spherical-shell + Winkler mantle restoring stiffness k_i = rho_m * g + E * T_e / R^2
// [N/m^3] (Brotchie & Silvester 1969; Turcotte 1974; Turcotte & Schubert 2014 Ch. 3 §3.17; Watts 2001). Continuous
// through g = 0 using mantissa/exponent scaling so large R (e.g. R = 1e155 m) avoids intermediate R^2 overflow.
// Distinguishes physical zero (g == 0 with planar R == 0 or molten T_e == 0 -> returns 0.0) from numerical underflow
// or overflow of a physically positive stiffness (returns quiet_NaN so callers reject unrepresentable operators).
[[nodiscard]] inline double computeFlexuralRestoringStiffnessNewtonsPerCubicMeter(
    double effectiveElasticThicknessMeters, double surfaceGravityMetersPerSecondSquared,
    double planetRadiusMeters) noexcept {
    if (!std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared < 0.0 ||
        !std::isfinite(effectiveElasticThicknessMeters) || !std::isfinite(planetRadiusMeters) ||
        planetRadiusMeters < 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const bool hasGravitySupport = surfaceGravityMetersPerSecondSquared > 0.0;
    const bool hasMembraneSupport = effectiveElasticThicknessMeters > 0.0 && planetRadiusMeters > 0.0;
    double restoringStiffnessNewtonsPerCubicMeter =
        tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter * surfaceGravityMetersPerSecondSquared;
    if (hasMembraneSupport) {
        int modulusExponent = 0;
        int thicknessExponent = 0;
        int radiusExponent = 0;
        const double modulusMantissa = std::frexp(lithosphereYoungsModulusPascals, &modulusExponent);
        const double thicknessMantissa = std::frexp(effectiveElasticThicknessMeters, &thicknessExponent);
        const double radiusMantissa = std::frexp(planetRadiusMeters, &radiusExponent);
        const double membraneStiffness =
            std::ldexp((modulusMantissa * thicknessMantissa) / (radiusMantissa * radiusMantissa),
                       modulusExponent + thicknessExponent - 2 * radiusExponent);
        restoringStiffnessNewtonsPerCubicMeter += membraneStiffness;
    }
    if (!std::isfinite(restoringStiffnessNewtonsPerCubicMeter) ||
        ((hasGravitySupport || hasMembraneSupport) && restoringStiffnessNewtonsPerCubicMeter <= 0.0)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return restoringStiffnessNewtonsPerCubicMeter;
}

// Squared flexural parameter alpha_flex^2 = sqrt(4 * D) / sqrt(k_i) [m^2]. Remains smoothly bounded through g = 0 by
// spherical-shell curvature (T_e * R / sqrt(3 * (1 - nu^2)) ~= 0.596 * T_e * R for nu = 0.25) on elastic spherical
// planets and vanishes smoothly as T_e -> 0+ or g -> +infinity. Returns quiet_NaN on unrepresentable stiffness.
[[nodiscard]] inline double computeFlexuralParameterSquaredMetersSquared(double effectiveElasticThicknessMeters,
                                                                         double surfaceGravityMetersPerSecondSquared,
                                                                         double planetRadiusMeters) noexcept {
    if (!std::isfinite(effectiveElasticThicknessMeters) || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        surfaceGravityMetersPerSecondSquared < 0.0 || !std::isfinite(planetRadiusMeters) || planetRadiusMeters < 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (effectiveElasticThicknessMeters <= 0.0) {
        return 0.0;
    }
    const double restoringStiffnessNewtonsPerCubicMeter = computeFlexuralRestoringStiffnessNewtonsPerCubicMeter(
        effectiveElasticThicknessMeters, surfaceGravityMetersPerSecondSquared, planetRadiusMeters);
    if (!std::isfinite(restoringStiffnessNewtonsPerCubicMeter)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (restoringStiffnessNewtonsPerCubicMeter <= 0.0) {
        return 0.0;
    }
    const double rigidityPrefactor = std::sqrt(lithosphereYoungsModulusPascals /
                                               (3.0 * (1.0 - lithospherePoissonsRatio * lithospherePoissonsRatio)));
    int prefactorExponent = 0;
    int thicknessExponent = 0;
    int rootThicknessExponent = 0;
    int rootStiffnessExponent = 0;
    const double prefactorMantissa = std::frexp(rigidityPrefactor, &prefactorExponent);
    const double thicknessMantissa = std::frexp(effectiveElasticThicknessMeters, &thicknessExponent);
    const double rootThicknessMantissa = std::frexp(std::sqrt(effectiveElasticThicknessMeters), &rootThicknessExponent);
    const double rootStiffnessMantissa =
        std::frexp(std::sqrt(restoringStiffnessNewtonsPerCubicMeter), &rootStiffnessExponent);
    return std::ldexp((prefactorMantissa * thicknessMantissa * rootThicknessMantissa) / rootStiffnessMantissa,
                      prefactorExponent + thicknessExponent + rootThicknessExponent - rootStiffnessExponent);
}

[[nodiscard]] inline double computeTrenchFlexuralParameterMeters(double effectiveElasticThicknessMeters,
                                                                 double surfaceGravityMetersPerSecondSquared,
                                                                 double planetRadiusMeters) noexcept {
    const double squaredMetersSquared = computeFlexuralParameterSquaredMetersSquared(
        effectiveElasticThicknessMeters, surfaceGravityMetersPerSecondSquared, planetRadiusMeters);
    return (std::isfinite(squaredMetersSquared) && squaredMetersSquared > 0.0) ? std::sqrt(squaredMetersSquared) : 0.0;
}

// Distributes subduction trench slab-pull forces independently per connected coherent elastic plate component via a
// locally conservative 2nd-order TPFA screened-Helmholtz flexural-envelope surrogate (M + K_flex) * p = F_raw
// (Droniou 2014; Patankar 1980; Hestenes & Stiefel 1952). Conductance requires BOTH CrustBoundaryRole::Interior AND
// matching non-zero plateIdentifier so unplated cells (plateIdentifier == 0) and inter-plate boundaries act as
// zero-flux free edges; both the solver graph and antisymmetric edge-flux reconstruction are derived from one single
// validated undirected edge list. Validity: strictly non-negative distributed forces (zero outer-rise forebulge) on
// general graphs; for a single boundary load on a homogeneous 1D profile, yields monotone exponential decay (decay
// length alpha_flex, continuum peak 1/2 of the 4th-order free-moment broken plate, monotone trench depth w_i = -2 p_i
// / k_i when k_i is spatially homogeneous; operates across IEEE-754 normal binary64 scales; unit-tested on SCVT
// L=4..L=5 spherical arcs and fine 1D strips down to dx = 250 m; production planetary grids are capped at SCVT L=7).
// Atomic commit-on-success: leaves `distributedSlabPullForcesNewtons` untouched on any failure.
[[nodiscard]] bool distributeSubductionTrenchFlexuralForces(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    std::span<const tectonicPlates::TectonicPlateCellState> plateCells,
    const crustEvolution::CrustPlanetState& crustState,
    std::span<const crustEvolution::CrustColumnStratigraphy> cellStratigraphies,
    double surfaceGravityMetersPerSecondSquared, std::vector<double>& distributedSlabPullForcesNewtons);

} // namespace derivean::simulation::planetaryIsostasy
