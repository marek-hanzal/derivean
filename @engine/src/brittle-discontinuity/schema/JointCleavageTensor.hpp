#pragma once

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::brittleDiscontinuity {

// 3D bed-thickness- and competence-scaled joint and bedding cleavage tensor
// (Ladeira & Price 1981, J. Struct. Geol. 3(2):179-183, DOI 10.1016/0191-8141(81)90013-4; docs/credits.md).
struct JointCleavageTensor {
    glm::dvec3 primaryJointNormalUnit{1.0, 0.0, 0.0};
    glm::dvec3 secondaryJointNormalUnit{0.0, 0.0, 1.0};
    glm::dvec3 beddingPlaneNormalUnit{0.0, 1.0, 0.0};
    double primaryJointSpacingMeters = 2.0;
    double secondaryJointSpacingMeters = 3.0;
    double beddingPartingSpacingMeters = 1.0;
    double meanHydraulicApertureMeters = minimumHydraulicFractureApertureMeters;
    double fractureDensityPerMeter = 0.5;
    double conjugateIntersectionAngleRadians = orthogonalJointIntersectionRadians;
};

} // namespace derivean::engine::brittleDiscontinuity
