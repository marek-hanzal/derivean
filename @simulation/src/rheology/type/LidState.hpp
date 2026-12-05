#pragma once

#include "geometry/type/Vec3.hpp"

#include <vector>

namespace derivean::rheology {

// Conductive lithospheric lid mechanics and emergent surface plate kinematics per Voronoi cell.
struct LidState {
    std::vector<float> solidLid;          // m local conductive lid thickness
    std::vector<float> viscosity;         // dimensionless effective viscoplastic viscosity η_eff
    std::vector<geometry::Vec3> velocity; // m/yr emergent plate velocity in ECEF ℝ³
    std::vector<float> divergence;        // 1/yr emergent surface divergence (>0 ridge, <0 subduction)
    std::vector<float> shearRate;         // 1/yr deviatoric horizontal strain invariant
    std::vector<float> strainRate;        // 1/yr second strain-rate invariant ε̇_II
    double peakLidSpeedMPerYear{};        // peak committed velocity on conductive solid lid cells
    double rmsLidSpeedMPerYear{};         // area-weighted RMS committed velocity on conductive solid lid cells
    bool operator==(const LidState&) const = default;
};

} // namespace derivean::rheology
