#pragma once

namespace derivean::simulation::postImpact {

struct PatchFaceHeat {
    double centerToSideJoulesPerSquareMeter = 0.0;
    double sideToCornerJoulesPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::postImpact
