#pragma once

#include "math/schema/Vector3Double.hpp"
#include "tectonic-plates/schema/PlatePairMarginCoupling.hpp"
#include "tectonic-plates/schema/SymmetricTensor3x3.hpp"

#include <span>
#include <vector>

namespace derivean::simulation::tectonicPlates {

// Solves the symmetric positive-definite coupled spherical rigid-plate torque-balance system
//     M_p^basal * omega_p + sum_{(p,q)} C_pq * (omega_p - omega_q) = T_p
// using Block-Jacobi Preconditioned Conjugate Gradient (PCG) (Forsyth & Uyeda 1975).
// Coupled margin terms obey exact action-reaction (tau_{p<-q} + tau_{q<-p} == 0) and vanish identically for
// common rigid-body rotation (omega_p == omega_q).
[[nodiscard]] bool solveCoupledPlateAngularVelocities(std::span<const SymmetricTensor3x3> plateBasalResistanceTensors,
                                                      std::span<const PlatePairMarginCoupling> marginCouplings,
                                                      std::span<const math::Vector3Double> plateDrivingTorques,
                                                      std::vector<math::Vector3Double>& angularVelocitiesOut);

} // namespace derivean::simulation::tectonicPlates
