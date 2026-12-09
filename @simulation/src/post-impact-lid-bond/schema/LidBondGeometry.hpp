#pragma once

namespace derivean::simulation::postImpact {

struct LidBondGeometry {
    // The test voxels are square in the horizontal plane, so this is also the contact width.
    double centerSpacingMeters;
    double faceHeightMeters;
};

} // namespace derivean::simulation::postImpact
