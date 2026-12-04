#pragma once

#include "geometry/type/Vec3.hpp"
#include "rheology/type/LidState.hpp"

#include <memory>
#include <span>

namespace derivean::grid { struct IcoGrid; }

namespace derivean::rheology {

struct LidMomentumGeometry;

struct ColumnMechanics {
    double surfaceKelvin{};
    double localMantleK{};
    double lidM{};
    double priorLidM{};
    double potential{};          // J/m² GPE from column load
    double restoringPotential{}; // J/m² restoring stiffness from column load
    double felsicM{};
    double cratonShare{};
    double effectiveFriction{};
    double magmaShare{};
    geometry::Vec3 basalTarget{};
};

struct RheologyContext {
    const grid::IcoGrid& grid;
    LidState& lid;
    std::shared_ptr<const LidMomentumGeometry>& lidGeometry;
    std::span<const ColumnMechanics> columns;
    std::span<float> damage{};
    std::span<const float> faultPlasticSlipM{};
    std::span<const geometry::Vec3> slabPull{};
    std::span<const double> passiveDragScale{};
    std::span<const double> triCompliance{};
    std::span<const double> donorStressGuide{};
    double mantlePotentialKelvin{};
    double surfaceKelvin{};
    double& lithosphereM;
    double& lastForceError;
    bool& lastSolveConverged;
    std::span<const geometry::Vec3> fabricAxis{};
    std::span<const float> fabricAnisotropy{};
};

} // namespace derivean::rheology
