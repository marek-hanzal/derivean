#pragma once

namespace derivean::simulation::planePoiseuilleFlow {

struct PlanePoiseuilleInput {
    double gapMeters;
    double channelLengthMeters;
    double channelWidthMeters;
    double dynamicViscosityPascalSeconds;
    double inletMinusOutletPressurePascals;
};

} // namespace derivean::simulation::planePoiseuilleFlow
