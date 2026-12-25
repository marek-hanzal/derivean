#pragma once

#include <cstddef>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Pure read-only per-column tectonic deformation and structural-gradient snapshot derived deterministically from
// committed PlanetColumns state without mutating simulation matter. Every array has size columnCount(). Local tangent
// components use the right-handed VoronoiSphereGrid basis (cellEastTangents, cellNorthTangents, cellDirections).
struct ColumnDeformationFieldSnapshot {
    // Killing-invariant negative horizontal divergence -(rateEastEast + rateNorthNorth) [1/s]
    // (> 0 shortening/compression, < 0 extension/stretching).
    std::vector<float> signedConvergencePerSecond;

    // Killing-invariant horizontal deviatoric shear rate max(0.5 * sqrt((rateEastEast - rateNorthNorth)^2 +
    // 4 * rateEastNorth^2), maximum incident rigid-spin-free edge tangential shear rate) [1/s] (>= 0).
    std::vector<float> deviatoricShearRatePerSecond;

    // Unit local tangent strike vector (principalStrikeEast^2 + principalStrikeNorth^2 = 1) perpendicular to the
    // dominant horizontal shortening or extension principal axis, smoothly stabilized across low-strain belts by
    // parallel-transported crustal-thickness, topographic, slab-pull, and lithospheric-fabric orientation tensors.
    std::vector<float> principalStrikeEast;
    std::vector<float> principalStrikeNorth;

    // Least-squares orthographic tangent gradient of elevationMeters [dimensionless, m/m].
    std::vector<float> topographicGradientEast;
    std::vector<float> topographicGradientNorth;

    // Continuous signed cross-strike asymmetry in [-1, 1] projected onto the right-hand cross-strike normal
    // (principalStrikeNorth, -principalStrikeEast) = cross(principalStrike, cellDirections), combining active
    // slab-pull direction and force with cross-strike elevation and felsic-thickness gradients.
    std::vector<float> scarpPolarityCrossStrike;

    // Maximum derived geometric-mean pair edge damage across incident Voronoi edges [0, 1].
    std::vector<float> maximumIncidentEdgeDamage;

    // Total silicate crustal thickness basaltThicknessMeters + felsicThicknessMeters [m].
    std::vector<float> crustalThicknessMeters;

    // Felsic silicate mass fraction felsic / (basalt + felsic) in [0, 1].
    std::vector<float> felsicSilicateFraction;

    [[nodiscard]] std::size_t columnCount() const noexcept {
        return signedConvergencePerSecond.size();
    }
};

} // namespace derivean::simulation::columnTectonics
